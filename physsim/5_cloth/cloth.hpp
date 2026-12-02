#include <vislab/core/array_fwd.hpp>

#include <Eigen/Eigen>
#include <memory>
#include <set>

namespace vislab
{
    class TrimeshGeometry;
}

namespace physsim
{
    /**
     * @brief Helper class for the implementation of cloth simulations.
     */
    struct Cloth
    {
    public:
        /**
         * @brief Enumeration of cloth solvers.
         */
        enum class ESolver
        {
            /**
             * @brief Symplectic Euler method.
             */
            Symplectic,
            /**
             * @brief Implicit Euler method.
             */
            Implicit
        };

        /**
         * @brief Enumeration of spring topologies.
         */
        enum class ETopology
        {
            /**
             * @brief Structural springs, i.e., horizontal and vertical connections.
             */
            Structural,

            /**
             * @brief Structural and diagonal springs, i.e., diagonal connections.
             */
            Diagonal
        };

        /**
         * @brief Struct that represents the connection of two nodes via a spring.
         */
        struct Spring
        {
            /**
             * @brief Start index of the spring.
             */
            int i_start;
            /**
             * @brief End index of the spring
             */
            int i_end;
            /**
             * @brief Rest length
             */
            double L;
        };
        /**
         * @brief Constructor for a new cloth.
         * @param resolution Resolution of the grid.
         * @param topology Connectivity of the springs.
         * @param origin Origin of the mesh grid.
         * @param axis1 Horizontal axis for the grid (x coordinate spacing).
         * @param axis2 Vertical axis for the grid (y coordinate spacing).
         */
        Cloth(const Eigen::Vector2i& resolution, const ETopology& topology, const Eigen::Vector3f& origin, const Eigen::Vector3f& axis1, const Eigen::Vector3f& axis2);

        /**
         * @brief Advance to next time step.
         * @param stepSize Numerical integration step size.
         */
        void advance(double stepSize);

        /**
         * @brief Resets the cloth back into its rest state.
         */
        void reset();

        /**
         * @brief Resolution of the cloth grid.
         * @return Grid resolution.
         */
        const Eigen::Vector2i& resolution() const;

        /**
         * @brief Pins a grid vertex.
         * @param gridIndex Index of vertex to hold fixed.
         */
        void pin(const Eigen::Vector2i& gridIndex);

        /**
         * @brief Unpins a grid vertex.
         * @param gridIndex Index of vertex to release.
         */
        void unpin(const Eigen::Vector2i& gridIndex);

        /**
         * @brief Mass of all bodies.
         */
        double mass;

        /**
         * @brief Stiffness coefficient of the springs.
         */
        double stiffness;

        /**
         * @brief Damping coefficient of the springs.
         */
        double damping;

        /**
         * @brief Gravitational acceleration.
         */
        Eigen::Vector3f gravity;

        /**
         * @brief Mesh that stores the geometry.
         */
        std::shared_ptr<vislab::TrimeshGeometry> mesh;

        /**
         * @brief Buffer that contains all spring velocities.
         */
        std::shared_ptr<vislab::Array3f> velocities;

        /**
         * @brief Selection of the solver to use.
         */
        ESolver solver;

        /**
         * @brief Collection of springs.
         */
        std::vector<Spring> springs;

    private:
        /**
         * @brief Helper function that computes a spring force from startPoint to endPoint.
         * @param startPoint Start of the spring, where the force is applied.
         * @param endPoint End of the spring.
         * @param L Rest length of the spring.
         * @return Spring force.
         */
        Eigen::Vector3f computeSpringForce(int64_t startPoint, int64_t endPoint, double L);

        /**
         * @brief Computes the stiffness matrix block that is reused four times inside the stiffness block of a single spring.
         * @param startPoint Start of the spring, where the force is applied.
         * @param endPoint End of the spring.
         * @param L Rest length of the spring.
         * @return Stiffness matrix block.
         */
        Eigen::Matrix3f computeStiffnessMatrix(int64_t startPoint, int64_t endPoint, double L);

        /**
         * @brief Advances to the next time step using a symplectic Euler.
         * @param stepSize Numerical integration step size.
         */
        void advanceSymplectic(double stepSize);

        /**
         * @brief Advances to the next time step using an implicit Euler.
         * @param stepSize Numerical integration step size.
         */
        void advanceImplicit(double stepSize);

        /**
         * @brief Linear indices of vertices that are fixed.
         */
        std::set<int> mFixed;

        /**
         * @brief Resolution of the grid.
         */
        Eigen::Vector2i mResolution;

        /**
         * @brief Connectivity of the springs.
         */
        ETopology mTopology;

        /**
         * @brief Origin of the mesh grid.
         */
        Eigen::Vector3f mOrigin;

        /**
         * @brief Horizontal axis for the grid (x coordinate spacing).
         */
        Eigen::Vector3f mAxis1;

        /**
         * @brief Vertical axis for the grid (y coordinate spacing).
         */
        Eigen::Vector3f mAxis2;

        /**
         * @brief Helper collection of variables being cached between frames of the implicit solver.
         */
        struct ImplicitCache
        {
            // Has the sparsity pattern + DOF map been built?
            bool initialized = false;

            // Total number of scalar DOFs in the full system (3 * N)
            int dim = 0;

            // Number of free scalar DOFs in the reduced system
            int freeCount = 0;

            // Whole-node DOF map:
            //   nodeDof[i] = base index of the 3 DOFs of node i in the reduced system
            //   nodeDof[i] = -1 if the node is pinned
            std::vector<int> nodeDof;

            // Reduced system matrix A_red (size freeCount x freeCount)
            Eigen::SparseMatrix<float> A_red;

            // Reduced RHS vector b_red (size freeCount)
            Eigen::VectorXf b_red;

            // Internal forces f_int[i] (3-vector per node)
            std::vector<Eigen::Vector3f> f_int;

            // K * (x_i - x_j) contributions per node
            std::vector<Eigen::Vector3f> Ke_x;

            // Ping-pong buffers for positions and velocities
            std::vector<Eigen::Vector3f> x_prev, x_next;
            std::vector<Eigen::Vector3f> v_prev, v_next;

            bool pcgInitialized = false;
            Eigen::VectorXf x_free_prev; // previous solution for warm-starting PCG
        };

        /**
         * @brief The implicit cache to be reused between iterations of the implicit solver.
         */
        ImplicitCache implicitCache;
    };
}
