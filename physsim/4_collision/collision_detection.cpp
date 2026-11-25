#include "collision_detection.hpp"

#include "gilbert_johnson_keerthi.hpp"
#include "transformed_mesh.hpp"

#include <vislab/core/array.hpp>
#include <vislab/graphics/actor.hpp>
#include <vislab/graphics/trimesh_geometry.hpp>
#include <vislab/geometry/surfaces.hpp>

#include <algorithm>
#include <iterator>

namespace physsim
{
    CollisionDetection::CollisionDetection(const std::vector<std::shared_ptr<RigidBody>>& objects)
        : mObjects(objects)
    {
    }

    void CollisionDetection::computeCollisionDetection(EBroadPhaseMethod broadPhaseMethod, double eps, double stepSize)
    {
        clearDataStructures();
        computeBroadPhase(broadPhaseMethod);
        computeNarrowPhase();
        applyImpulse(eps, stepSize);
    }

    void CollisionDetection::computeBroadPhase(EBroadPhaseMethod broadPhaseMethod)
    {
        // compute possible collisions
        mOverlappingBodys.clear();

        switch (broadPhaseMethod)
        {
        case EBroadPhaseMethod::None:
        {
            for (std::size_t i = 0; i < mObjects.size(); i++)
            {
                for (std::size_t j = i + 1; j < mObjects.size(); j++)
                {
                    if (mObjects[i]->type() == RigidBody::EType::Dynamic || mObjects[j]->type() == RigidBody::EType::Dynamic)
                        mOverlappingBodys.push_back(std::make_pair(i, j));
                }
            }
            break;
        }

        case EBroadPhaseMethod::AABB:
        {
            // compute bounding boxes
            std::vector<Eigen::AlignedBox3d> aabbs(mObjects.size());
            for (std::size_t i = 0; i < aabbs.size(); i++)
            {
                aabbs[i] = mObjects[i]->worldBounds();
            }
            for (std::size_t i = 0; i < mObjects.size(); i++)
            {
                for (std::size_t j = i + 1; j < mObjects.size(); j++)
                {
                    // add pair of objects to possible collision if their bounding boxes overlap
                    if (mObjects[i]->type() == RigidBody::EType::Dynamic || mObjects[j]->type() == RigidBody::EType::Dynamic)
                    {
                        if (aabbs[i].intersects(aabbs[j]))
                        {
                            mOverlappingBodys.push_back(std::make_pair(i, j));
                        }
                    }
                }
            }
            break;
        }

        case EBroadPhaseMethod::SweepAndPrune:
        {
            struct Entry
            {
                Eigen::AlignedBox3d bounds;
                std::size_t body;
            };

            std::vector<Entry> entries;
            entries.reserve(mObjects.size());
            Eigen::AlignedBox3d centers;
            for (std::size_t i = 0; i < mObjects.size(); ++i)
            {
                const auto bounds = mObjects[i]->worldBounds();
                if (bounds.isEmpty())
                    continue;
                centers.extend(bounds.center());
                entries.push_back({ bounds, i });
            }
            if (entries.size() < 2)
                break;

            // Sweep along the widest spread of centers (e.g. vertical for a stack).
            Eigen::Index axis;
            centers.sizes().maxCoeff(&axis);
            std::sort(entries.begin(), entries.end(), [axis](const Entry& a, const Entry& b) {
                return a.bounds.min()[axis] < b.bounds.min()[axis];
            });

            for (auto first = entries.begin(); first != entries.end(); ++first)
            {
                for (auto second = std::next(first); second != entries.end(); ++second)
                {
                    // Later boxes start even farther away. Equality still counts as contact.
                    if (second->bounds.min()[axis] > first->bounds.max()[axis])
                        break;
                    if (mObjects[first->body]->type() == RigidBody::EType::Static &&
                        mObjects[second->body]->type() == RigidBody::EType::Static)
                        continue;
                    if (first->bounds.intersects(second->bounds))
                        mOverlappingBodys.push_back(std::minmax(first->body, second->body));
                }
            }

            // Keep contact processing in the same body order as the AABB method.
            std::sort(mOverlappingBodys.begin(), mOverlappingBodys.end());
            break;
        }
        }
    }

    void CollisionDetection::computeNarrowPhase()
    {
        // iterate through all pairs of possible collisions
        for (auto overlap : mOverlappingBodys)
        {
            mPenetratingVertices.clear();
            mPenetratingEdges.clear();
            std::vector<Contact> temp_contacts[2];
            // compute intersection of a with b first and intersection
            // of b with a and store results in temp_contacts
            for (int switcher = 0; switcher < 2; switcher++)
            {
                RigidBody* a =
                    mObjects[(!switcher) ? overlap.first
                                         : overlap.second]
                        .get();
                RigidBody* b =
                    mObjects[(!switcher) ? overlap.second
                                         : overlap.first]
                        .get();

                auto a_trimesh = a->actor()->components.get<const vislab::TrimeshGeometry>();
                auto b_trimesh = b->actor()->components.get<const vislab::TrimeshGeometry>();

                auto a_transform = a->actor()->components.get<const vislab::Transform>();
                auto b_transform = b->actor()->components.get<const vislab::Transform>();

                TransformedMesh a_tmesh(
                    *a_transform,
                    *a_trimesh->positions.get(),
                    *a_trimesh->indices.get());

                TransformedMesh b_tmesh(
                    *b_transform,
                    *b_trimesh->positions.get(),
                    *b_trimesh->indices.get());

                Contact contact = GilbertJohnsonKeerthi::findCollisionGJK(a_tmesh, b_tmesh);
                if (contact.type != ContactType::None)
                {
                    contact.a = a;
                    contact.b = b;
                    temp_contacts[switcher].push_back(contact);
                }
            }
            // look for vertexFace
            bool found = false;
            for (int i = 0; i < 2; i++)
            {
                for (const auto& cont : temp_contacts[i])
                {
                    if (cont.type == ContactType::Vertex_Face)
                    {
                        mContacts.push_back(cont);
                        found = true;
                        break;
                    }
                }
                if (found)
                {
                    break;
                }
            }
            if (found)
            {
                continue;
            }

            // take single edgeedge if possible
            if (temp_contacts[0].size() > 0 &&
                temp_contacts[0].size() < temp_contacts[1].size())
            {
                for (int i = 0; i < temp_contacts[0].size(); i++)
                {
                    mContacts.push_back(temp_contacts[0][i]);
                }
            }
            else if (temp_contacts[1].size() > 0 &&
                     temp_contacts[0].size() >
                         temp_contacts[1].size())
            {
                for (int i = 0; i < temp_contacts[1].size(); i++)
                {
                    mContacts.push_back(temp_contacts[1][i]);
                }
            }
            else if (temp_contacts[0].size() > 0)
            {
                for (int i = 0; i < temp_contacts[0].size(); i++)
                {
                    mContacts.push_back(temp_contacts[0][i]);
                }
            }
            else if (temp_contacts[1].size() > 0)
            {
                for (int i = 0; i < temp_contacts[1].size(); i++)
                {
                    mContacts.push_back(temp_contacts[1][i]);
                }
            }
        }
    }

    void CollisionDetection::applyImpulse(double eps, double stepSize)
    {
        // see here fore more information: https://en.wikipedia.org/wiki/Collision_response
        if (stepSize <= 0)
            return;

        // compute impulse for all contacts
        for (const auto& contact : mContacts)
        {
            // compute relative velocity and skip if the bodies are already moving apart
            Eigen::Vector3d vrel_vec = contact.b->velocity(contact.p) - contact.a->velocity(contact.p);
            double vrel              = contact.n.dot(vrel_vec);
            if (vrel <= 0)
            {
                // bodies are moving apart
                continue;
            }

            // contact points ra and rb translated to local frame
            Eigen::Vector3d ra = contact.p - contact.a->position();
            Eigen::Vector3d rb = contact.p - contact.b->position();

            const Eigen::Vector3d angularA = ra.cross(contact.n);
            const Eigen::Vector3d angularB = rb.cross(contact.n);
            double inverseEffectiveMass = 0.0;
            if (contact.a->type() == RigidBody::EType::Dynamic)
                inverseEffectiveMass += contact.a->massInverse() + angularA.dot(contact.a->inertiaWorldInverse() * angularA);
            if (contact.b->type() == RigidBody::EType::Dynamic)
                inverseEffectiveMass += contact.b->massInverse() + angularB.dot(contact.b->inertiaWorldInverse() * angularB);

            if (inverseEffectiveMass <= 0)
                continue;

            // Integrate the impulse as a constant force over this time step.
            const Eigen::Vector3d force = ((1.0 + eps) * vrel / inverseEffectiveMass / stepSize) * contact.n;
            contact.a->applyForce(force, contact.p);
            contact.b->applyForce(-force, contact.p);
        }
    }

    void CollisionDetection::clearDataStructures()
    {
        mPenetratingEdges.clear();
        mPenetratingVertices.clear();
        mOverlappingBodys.clear();
        mContacts.clear();
    }
}
