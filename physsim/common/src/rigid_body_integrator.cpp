#include "rigid_body_integrator.hpp"

#include "rigid_body.hpp"

#include <Eigen/QR>

namespace physsim
{
    void explicitEuler(RigidBody& body, double stepSize)
    {
        // get current position and rotation of the body
        Eigen::Vector3d x    = body.position();
        Eigen::Quaterniond q = body.rotation();

        // get current linear and angular velocity of the body
        Eigen::Vector3d v = body.linearVelocity();
        Eigen::Vector3d w = body.angularVelocity();

        // update position of the body using the linear velocity and update body accordingly
        Eigen::Vector3d xnew = x + stepSize * v;
        body.setPosition(xnew);

        // quaternion-based angular velocity update of rotation and update body accordingly
        Eigen::Quaterniond wq(0, w.x(), w.y(), w.z());
        Eigen::Quaterniond qnew = (q + 0.5 * stepSize * wq * q).normalized();
        body.setRotation(qnew);

        // get current linear and angular momentum of body
        Eigen::Vector3d p = body.linearMomentum();
        Eigen::Vector3d l = body.angularMomentum();

        // get force and torque that are currently applied to body
        Eigen::Vector3d f = body.force();
        Eigen::Vector3d t = body.torque();

        // compute new linear momentum
        Eigen::Vector3d pnew = p + stepSize * f;

        // convert from linear momentum to linear velocity and update the body accordingly
        Eigen::Vector3d vnew = body.massInverse() * pnew;
        body.setLinearVelocity(vnew);

        // compute new angular momentum
        Eigen::Matrix3d I    = body.inertiaWorld();
        Eigen::Vector3d lnew = l + stepSize * (t - w.cross(I * w));

        // convert from angular momentum to angular velocity and update the body accordingly
        Eigen::Vector3d wnew = body.inertiaWorldInverse() * lnew;
        body.setAngularVelocity(wnew);
    }

    void symplecticEuler(RigidBody& body, double stepSize)
    {
        const Eigen::Vector3d x = body.position();
        const Eigen::Quaterniond q = body.rotation();
        const Eigen::Vector3d w = body.angularVelocity();

        const Eigen::Vector3d pNew = body.linearMomentum() + stepSize * body.force();
        const Eigen::Vector3d vNew = body.massInverse() * pNew;
        const Eigen::Vector3d gyro = w.cross(body.inertiaWorld() * w);
        const Eigen::Vector3d wNew =
            w + stepSize * body.inertiaWorldInverse() * (body.torque() - gyro);

        body.setLinearVelocity(vNew);
        body.setAngularVelocity(wNew);
        body.setPosition(x + stepSize * vNew);

        const Eigen::Quaterniond wq(0, wNew.x(), wNew.y(), wNew.z());
        body.setRotation((q + 0.5 * stepSize * wq * q).normalized());
    }

    void implicitEuler(RigidBody& body, double stepSize)
    {
        const Eigen::Vector3d x = body.position();
        const Eigen::Quaterniond q = body.rotation();

        const Eigen::Vector3d pNew = body.linearMomentum() + stepSize * body.force();
        const Eigen::Vector3d vNew = body.massInverse() * pNew;

        // Take one Newton step in body coordinates, where the inertia tensor is constant.
        const Eigen::Matrix3d& inertiaBody = body.inertiaBody();
        const Eigen::Vector3d wBody = q.conjugate() * body.angularVelocity();
        const Eigen::Vector3d momentumBody = inertiaBody * wBody;
        const Eigen::Vector3d residual = stepSize * wBody.cross(momentumBody);
        const Eigen::Matrix3d jacobian =
            inertiaBody + stepSize * (skew(wBody) * inertiaBody - skew(momentumBody));
        const Eigen::Vector3d deltaWBody = jacobian.colPivHouseholderQr().solve(-residual);

        // Apply the external torque explicitly in world coordinates.
        const Eigen::Vector3d wNew =
            q * (wBody + deltaWBody) + stepSize * body.inertiaWorldInverse() * body.torque();

        body.setLinearVelocity(vNew);
        body.setAngularVelocity(wNew);
        body.setPosition(x + stepSize * vNew);

        const Eigen::Quaterniond wq(0, wNew.x(), wNew.y(), wNew.z());
        body.setRotation((q + 0.5 * stepSize * wq * q).normalized());
    }
}
