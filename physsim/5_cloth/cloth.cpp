#include "cloth.hpp"

#include <cmath>

#include <vislab/core/array.hpp>
#include <vislab/geometry/surfaces.hpp>
#include <vislab/geometry/vertex_normals.hpp>
#include <vislab/graphics/trimesh_geometry.hpp>

namespace physsim
{
    Cloth::Cloth(const Eigen::Vector2i& resolution, const ETopology& topology, const Eigen::Vector3f& origin, const Eigen::Vector3f& axis1, const Eigen::Vector3f& axis2)
        : mResolution(resolution)
        , mTopology(topology)
        , mOrigin(origin)
        , mAxis1(axis1)
        , mAxis2(axis2)
        , solver(ESolver::Implicit)
    {
        // allocate mesh
        mesh = std::make_shared<vislab::TrimeshGeometry>();

        // create buffer to hold the spring positions
        mesh->positions = std::make_shared<vislab::Array3f>();
        mesh->positions->setSize(resolution.prod());

        // create buffer to hold the normals
        mesh->normals = std::make_shared<vislab::Array3f>();
        mesh->normals->setSize(resolution.prod());

        // create buffer to hold the spring velocities
        velocities = std::make_shared<vislab::Array3f>();
        velocities->setSize(resolution.prod());

        mesh->indices = std::make_shared<vislab::Array3u>();
        mesh->indices->setSize((resolution.x() - 1) * (resolution.y() - 1) * 2);
        int index = 0;
        for (int iy = 0; iy < resolution.y() - 1; ++iy)
            for (int ix = 0; ix < resolution.x() - 1; ++ix)
            {
                int i00 = (iy + 0) * resolution.x() + (ix + 0);
                int i01 = (iy + 1) * resolution.x() + (ix + 0);
                int i10 = (iy + 0) * resolution.x() + (ix + 1);
                int i11 = (iy + 1) * resolution.x() + (ix + 1);
                mesh->indices->setValue(index++, Eigen::Vector3u(i00, i01, i10));
                mesh->indices->setValue(index++, Eigen::Vector3u(i01, i11, i10));
            }

        // add springs according to the spring topology
        float Lx  = mAxis1.norm();
        float Ly  = mAxis2.norm();
        float Lxy = (mAxis1 + mAxis2).norm();
        float Lyx = (mAxis2 - mAxis1).norm();
        for (int i = 0; i < mResolution.prod(); ++i)
        {
            // early out if the start of the spring is fixed
            if (mFixed.find(i) != mFixed.end())
                continue;

            // vertex grid indices
            int ix = i % mResolution.x();
            int iy = i / mResolution.x();

            if (mTopology == ETopology::Structural)
            {
                if (ix > 0)
                    springs.push_back(Spring{ i, i - 1, Lx });
                if (ix < mResolution.x() - 1)
                    springs.push_back(Spring{ i, i + 1, Lx });
                if (iy > 0)
                    springs.push_back(Spring{ i, i - mResolution.x(), Ly });
                if (iy < mResolution.y() - 1)
                    springs.push_back(Spring{ i, i + mResolution.x(), Ly });
            }
            else if (mTopology == ETopology::Diagonal)
            {
                if (ix > 0)
                    springs.push_back(Spring{ i, i - 1, Lx });
                if (ix < mResolution.x() - 1)
                    springs.push_back(Spring{ i, i + 1, Lx });
                if (iy > 0)
                    springs.push_back(Spring{ i, i - mResolution.x(), Ly });
                if (iy < mResolution.y() - 1)
                    springs.push_back(Spring{ i, i + mResolution.x(), Ly });
                if (ix > 0 && iy > 0)
                    springs.push_back(Spring{ i, i - 1 - mResolution.x(), Lxy });
                if (ix > 0 && iy < mResolution.y() - 1)
                    springs.push_back(Spring{ i, i - 1 + mResolution.x(), Lyx });
                if (ix < mResolution.x() - 1 && iy > 0)
                    springs.push_back(Spring{ i, i + 1 - mResolution.x(), Lyx });
                if (ix < mResolution.x() - 1 && iy < mResolution.y() - 1)
                    springs.push_back(Spring{ i, i + 1 + mResolution.x(), Lxy });
            }
        }

        reset();
    }

    void Cloth::advance(double stepSize)
    {
        if (stepSize == 0)
            return;

        // advance based on the chosen solver
        switch (solver)
        {
        case ESolver::Symplectic:
            implicitCache.initialized = false;
            advanceSymplectic(stepSize);
            break;
        case ESolver::Implicit:
            advanceImplicit(stepSize);
            break;
        }

        // recompute the vertex normals
        vislab::VertexNormals3f::computeNormals(mesh->positions, mesh->indices, mesh->normals);

        // notify that mesh positions have changed
        mesh->markChanged();
    }

    void Cloth::advanceSymplectic(double stepSize)
    {
        // compute internal forces first from the current positions
        std::vector<Eigen::Vector3f> f_ints(mResolution.prod(), Eigen::Vector3f::Zero());
        for (auto& spring : springs)
            f_ints[spring.i_start] += computeSpringForce(spring.i_start, spring.i_end, spring.L);

        const float h = static_cast<float>(stepSize);
        const float decay = static_cast<float>(std::exp(-damping * stepSize));

        // symplectic euler update
#ifndef _DEBUG
#pragma omp parallel for
#endif
        for (int i = 0; i < mResolution.prod(); ++i)
        {
            // early out if the start of the spring is fixed
            if (mFixed.find(i) != mFixed.end())
                continue;

            // get position and velocity
            Eigen::Vector3f x = mesh->positions->getValue(i);
            Eigen::Vector3f v = velocities->getValue(i);

            const Eigen::Vector3f acceleration = gravity + f_ints[i] / static_cast<float>(mass);
            const Eigen::Vector3f vnew = decay * (v + h * acceleration);
            const Eigen::Vector3f xnew = x + h * vnew;

            // store position and velocity
            mesh->positions->setValue(i, xnew);
            velocities->setValue(i, vnew);
        }
    }

    void Cloth::advanceImplicit(double stepSize)
    {
        const int N   = mResolution.prod();
        const int dim = 3 * N;

        const float m  = static_cast<float>(mass);
        const float h  = static_cast<float>(stepSize);
        const float h2 = h * h;

        if (N == 0)
            return;

        auto& cache = implicitCache;

        // Initialize ping-pong buffers (positions and velocities)
        if (!cache.initialized || cache.dim != dim)
        {
            cache.x_prev.resize(N);
            cache.x_next.resize(N);
            cache.v_prev.resize(N);
            cache.v_next.resize(N);

            for (int i = 0; i < N; ++i)
            {
                cache.x_prev[i] = mesh->positions->getValue(i);
                cache.v_prev[i] = velocities->getValue(i);
            }

            cache.dim         = dim;
            cache.initialized = false; // force full rebuild of system data below
        }

        auto& x_prev = cache.x_prev;
        auto& v_prev = cache.v_prev;
        auto& x_next = cache.x_next;
        auto& v_next = cache.v_next;

        // Build DOF map and sparsity pattern (only when topology / pin set changes)
        if (!cache.initialized)
        {
            // Whole-node DOF map:
            //   nodeDof[i] = base index of the 3 DOFs of node i in the reduced system
            //   nodeDof[i] = -1 if node i is pinned (all 3 components fixed)
            cache.nodeDof.resize(N);
            cache.freeCount = 0;

            for (int i = 0; i < N; ++i)
            {
                bool pinned = (mFixed.find(i) != mFixed.end());

                if (pinned)
                {
                    cache.nodeDof[i] = -1;
                }
                else
                {
                    cache.nodeDof[i] = cache.freeCount;
                    cache.freeCount += 3; // x, y, z
                }
            }

            // Nothing to solve if all nodes are pinned
            if (cache.freeCount == 0)
            {
                cache.initialized = true;
                return;
            }

            // Allocate reduced matrix with correct sparsity pattern
            cache.A_red.resize(cache.freeCount, cache.freeCount);

            std::vector<Eigen::Triplet<float>> trip;
            trip.reserve(static_cast<int>(springs.size()) * 12 + cache.freeCount);

            // Mass diagonal pattern: one 3x3 diagonal block per free node
            for (int i = 0; i < N; ++i)
            {
                int base = cache.nodeDof[i];
                if (base >= 0)
                {
                    trip.emplace_back(base + 0, base + 0, 0.0f);
                    trip.emplace_back(base + 1, base + 1, 0.0f);
                    trip.emplace_back(base + 2, base + 2, 0.0f);
                }
            }

            // Spring pattern: each spring and its reverse together contribute a 6x6 block
            for (const auto& spring : springs)
            {
                int i = spring.i_start;
                int j = spring.i_end;

                int bi = cache.nodeDof[i];
                int bj = cache.nodeDof[j];

                bool i_free = (bi >= 0);
                bool j_free = (bj >= 0);

                if (!i_free && !j_free)
                    continue;

                for (int rr = 0; rr < 3; ++rr)
                {
                    for (int cc = 0; cc < 3; ++cc)
                    {
                        if (i_free)
                            trip.emplace_back(bi + rr, bi + cc, 0.0f);

                        if (j_free)
                            trip.emplace_back(bj + rr, bj + cc, 0.0f);

                        if (i_free && j_free)
                        {
                            trip.emplace_back(bi + rr, bj + cc, 0.0f);
                            trip.emplace_back(bj + rr, bi + cc, 0.0f);
                        }
                    }
                }
            }

            cache.A_red.setFromTriplets(trip.begin(), trip.end());
            cache.A_red.makeCompressed();

            cache.b_red.resize(cache.freeCount);
            cache.f_int.resize(N);
            cache.Ke_x.resize(N);

            cache.x_free_prev.resize(cache.freeCount);
            for (int i = 0; i < N; ++i)
            {
                int base = cache.nodeDof[i];
                if (base >= 0)
                    cache.x_free_prev.segment<3>(base) = x_prev[i];
            }

            cache.initialized = true;
        }

        if (cache.freeCount == 0)
            return;

        // -------------------------------------------------------------------------
        // 1. Compute internal spring forces f_int at x_prev
        //    (only at i_start; the reverse spring adds the opposite force at i_end)
        // -------------------------------------------------------------------------
        for (int i = 0; i < N; ++i)
            cache.f_int[i] = Eigen::Vector3f::Zero();

        for (const auto& spring : springs)
        {
            Eigen::Vector3f f = computeSpringForce(
                spring.i_start,
                spring.i_end,
                spring.L);

            cache.f_int[spring.i_start] += f;
        }

        // -------------------------------------------------------------------------
        // 2. Compute K * (x_i - x_j) for each spring
        //    (only at i_start; the reverse spring adds the term at i_end)
        // -------------------------------------------------------------------------
        for (int i = 0; i < N; ++i)
            cache.Ke_x[i] = Eigen::Vector3f::Zero();

        for (const auto& spring : springs)
        {
            Eigen::Vector3f xi   = x_prev[spring.i_start];
            Eigen::Vector3f xj   = x_prev[spring.i_end];
            Eigen::Vector3f diff = xi - xj;

            Eigen::Matrix3f K = computeStiffnessMatrix(
                spring.i_start,
                spring.i_end,
                spring.L);

            cache.Ke_x[spring.i_start] += K * diff;
        }

        // -------------------------------------------------------------------------
        // 3. Build reduced RHS b_red
        //
        // For each free node i:
        //   rhs_i = m (x_i + h v_i) + h^2 (f_int_i + Kx_i + f_ext)
        // and we write its 3 components into b_red at nodeDof[i] + {0,1,2}.
        // Pinned nodes do not write into b_red.
        // -------------------------------------------------------------------------
        cache.b_red.setZero();
        Eigen::Vector3f fext = m * gravity;

        for (int i = 0; i < N; ++i)
        {
            int base = cache.nodeDof[i];
            if (base < 0)
                continue; // pinned

            cache.b_red.segment<3>(base) = m * (x_prev[i] + h * v_prev[i])
                                         + h2 * (cache.f_int[i] + cache.Ke_x[i] + fext);
        }

        // -------------------------------------------------------------------------
        // 4. Clear A_red values (keep sparsity pattern) and add mass matrix
        // -------------------------------------------------------------------------
        for (int col = 0; col < cache.A_red.outerSize(); ++col)
        {
            for (Eigen::SparseMatrix<float>::InnerIterator it(cache.A_red, col); it; ++it)
                it.valueRef() = 0.0f;
        }

        // Add mass diagonal blocks: m * I_3 for each free node
        for (int i = 0; i < N; ++i)
        {
            int base = cache.nodeDof[i];
            if (base < 0)
                continue; // pinned

            cache.A_red.coeffRef(base + 0, base + 0) += m;
            cache.A_red.coeffRef(base + 1, base + 1) += m;
            cache.A_red.coeffRef(base + 2, base + 2) += m;
        }

        // -------------------------------------------------------------------------
        // 5. Add spring stiffness contributions to A_red and b_red
        //
        // Every spring is stored twice (i->j and vice versa), so each directed spring
        // fills the block row of its start node i:
        //
        // row i: [ +K   -K ]
        //
        // Since the reverse spring fills row j, and K_ji = K_ij, the assembled matrix
        // is the symmetric 6x6 block for each spring:
        //
        //   [ +K   -K ]
        //   [ -K   +K ]
        //
        // When one node is pinned and the other is free, the coupling terms
        // involving the pinned node are moved to the RHS for the free node:
        //
        //   A_ij x_j (with j pinned) is moved as -A_ij x_j to the RHS row i.
        // -------------------------------------------------------------------------
        for (const auto& spring : springs)
        {
            int i = spring.i_start;
            int j = spring.i_end;

            int bi = cache.nodeDof[i]; // base DOF index for node i (or -1 if pinned)
            int bj = cache.nodeDof[j]; // base DOF index for node j (or -1 if pinned)

            bool i_free = (bi >= 0);
            bool j_free = (bj >= 0);

            // Nothing to do if the start node ispinned
            if (!i_free)
                continue;

            Eigen::Matrix3f K = computeStiffnessMatrix(i, j, spring.L);

            const Eigen::Vector3f& xj = x_prev[j];

            for (int rr = 0; rr < 3; ++rr)
            {
                for (int cc = 0; cc < 3; ++cc)
                {
                    float val = h2 * K(rr, cc);
                    if (val == 0.0f)
                        continue;

                    // A_ii block: +K
                    cache.A_red.coeffRef(bi + rr, bi + cc) += val;

                    // A_ij block: -K
                    if (j_free)
                    {
                        cache.A_red.coeffRef(bi + rr, bj + cc) -= val;
                    }
                    else
                    {
                        // j is pinned:
                        // original term in row i: A_ij x_j = (-val) * xj[cc]
                        // move to RHS as -A_ij x_j = -(-val) * xj[cc] = +val * xj[cc]
                        cache.b_red[bi + rr] += val * xj[cc];
                    }
                }
            }
        }

        // -------------------------------------------------------------------------
        // 6. Solve A_red * x_free = b_red with a PCG solver, warm-started
        // -------------------------------------------------------------------------
        Eigen::ConjugateGradient<
            Eigen::SparseMatrix<float>,
            Eigen::Lower | Eigen::Upper,
            Eigen::DiagonalPreconditioner<float>>
            pcg;

        pcg.setMaxIterations(std::min(cache.freeCount, 50));
        pcg.setTolerance(1e-6f);
        pcg.compute(cache.A_red);

        Eigen::VectorXf x_free = pcg.solveWithGuess(cache.b_red, cache.x_free_prev);

        // memorize solution for next frame
        cache.x_free_prev = x_free;

        // -------------------------------------------------------------------------
        // 7. Reconstruct full x_next and v_next from reduced solution
        // -------------------------------------------------------------------------
        const float decay = static_cast<float>(std::exp(-damping * stepSize));
        for (int i = 0; i < N; ++i)
        {
            int base = cache.nodeDof[i];
            Eigen::Vector3f pos;

            if (base >= 0)
            {
                pos[0] = x_free[base + 0];
                pos[1] = x_free[base + 1];
                pos[2] = x_free[base + 2];
            }
            else
            {
                // Pinned node: keep previous position
                pos = x_prev[i];
            }

            // Store position and velocity.
            x_next[i] = pos;
            v_next[i] = decay * ((pos - x_prev[i]) / h);
        }

        // -------------------------------------------------------------------------
        // 8. Swap buffers and copy positions back to the render mesh
        // -------------------------------------------------------------------------
        std::swap(cache.x_prev, cache.x_next);
        std::swap(cache.v_prev, cache.v_next);

        // write result to mesh for rendering
        for (int i = 0; i < N; ++i)
        {
            mesh->positions->setValue(i, cache.x_prev[i]);
            velocities->setValue(i, cache.v_prev[i]);
        }
    }

    void Cloth::reset()
    {
        const int Nx = mResolution.x();
        const int Ny = mResolution.y();
        const int N  = Nx * Ny;

        // reset mesh positions to the initial grid
        for (int iy = 0; iy < Ny; ++iy)
        {
            for (int ix = 0; ix < Nx; ++ix)
            {
                int idx             = iy * Nx + ix;
                Eigen::Vector3f pos = mOrigin + ix * mAxis1 + iy * mAxis2;
                mesh->positions->setValue(idx, pos);
            }
        }

        // reset velocities
        velocities->setZero();

        // reset implicit solver cache (wipes everything)
        implicitCache = ImplicitCache();

        // allocate buffers to the right size
        implicitCache.x_prev.resize(N);
        implicitCache.x_next.resize(N);
        implicitCache.v_prev.resize(N);
        implicitCache.v_next.resize(N);

        // reinitialize simulation-side buffers from renderer
        for (int i = 0; i < N; ++i)
        {
            implicitCache.x_prev[i] = mesh->positions->getValue(i);

            implicitCache.v_prev[i] =
                velocities->getValue(i);
        }

        // mark cache as uninitialized so advanceImplicit() rebuilds DOF map + pattern
        implicitCache.initialized = false;
    }

    const Eigen::Vector2i& Cloth::resolution() const
    {
        return mResolution;
    }

    void Cloth::pin(const Eigen::Vector2i& gridIndex)
    {
        const int index = gridIndex.y() * mResolution.x() + gridIndex.x();
        if (mFixed.insert(index).second)
        {
            velocities->setValue(index, Eigen::Vector3f::Zero());
            implicitCache.initialized = false;
        }
    }

    void Cloth::unpin(const Eigen::Vector2i& gridIndex)
    {
        if (mFixed.erase(gridIndex.y() * mResolution.x() + gridIndex.x()))
            implicitCache.initialized = false;
    }

    Eigen::Vector3f Cloth::computeSpringForce(int64_t startPoint, int64_t endPoint, double L)
    {
        // get start and end position of spring
        Eigen::Vector3f startPos = mesh->positions->getValue(startPoint);
        Eigen::Vector3f endPos   = mesh->positions->getValue(endPoint);

        const Eigen::Vector3f offset = endPos - startPos;
        const float length = offset.norm();
        if (length == 0)
            return Eigen::Vector3f::Zero();
        return static_cast<float>(stiffness * (length - L)) * (offset / length);
    }

    Eigen::Matrix3f Cloth::computeStiffnessMatrix(int64_t startPoint, int64_t endPoint, double L)
    {
        const Eigen::Vector3f offset = implicitCache.x_prev[endPoint] - implicitCache.x_prev[startPoint];
        const float length = offset.norm();
        if (length == 0)
            return Eigen::Matrix3f::Zero();

        const Eigen::Vector3f direction = offset / length;
        const Eigen::Matrix3f axial = direction * direction.transpose();
        // Clamp the negative transverse eigenvalues under compression so PCG stays positive definite.
        const float transverse = std::max(0.f, 1.f - static_cast<float>(L) / length);
        return static_cast<float>(stiffness) * (axial + transverse * (Eigen::Matrix3f::Identity() - axial));
    }
}
