/**
 * @file Lattice_kernel.hpp
 * @brief Energy, forces and torques of one lattice interaction of the
 * bonded protein assembly, in closed form and without allocation.
 *
 * The energy is the one Mesh::gag_accumulate_interaction_energy() sums,
 * term for term: a harmonic bond between the two interfaces (sigma), a
 * harmonic angle at each interface between its COM and the other interface
 * (theta1, theta2) and, in the idealized mode, a harmonic torsion of the
 * reference points about the COM-COM axis (omega); otherwise the torsion
 * COM1-interface1-interface2-COM2 enters through phi1, phi2 and omega. The
 * interfaces and reference points ride rigidly on their subunits, so the
 * generalized force on a subunit is the force on its COM (the sum of the
 * point gradients of its three points, negated) and the torque about its
 * COM (the lever arm of each point crossed into that point's gradient,
 * negated, which is -dE/dtheta for a rotation of the body by the small
 * angle vector theta about its COM). Central differences of the same energy
 * reproduce these to the differencing error (tests/test_protein_assembly.cpp).
 */
#pragma once

#include <cmath>

namespace lattice_kernel
{

/// One interaction with its constants: subunit indices, the local interface
/// and reference vectors, and the rest values.
struct Term
{
    int subunit1 = -1;
    int subunit2 = -1;
    double local1[3] = {0.0, 0.0, 0.0};     ///< interface 1 in subunit 1's frame
    double local2[3] = {0.0, 0.0, 0.0};     ///< interface 2 in subunit 2's frame
    double reference1[3] = {0.0, 0.0, 0.0}; ///< reference point of subunit 1, its frame
    double reference2[3] = {0.0, 0.0, 0.0};
    bool hasReference = false;
    double sigma0 = 0.0;
    double theta10 = 0.0;
    double theta20 = 0.0;
    double phi10 = 0.0;
    double phi20 = 0.0;
    double omega0 = 0.0;
};

/// A subunit's pose: COM and rotation (row-major 3x3).
struct Pose
{
    double com[3] = {0.0, 0.0, 0.0};
    double rotation[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
};

struct Stiffness
{
    double kSigma = 0.0;
    double kTheta = 0.0;
    double kPhi = 0.0;
    double kOmega = 0.0;
    bool idealized = true;
};

inline double dot3(const double *a, const double *b)
{
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

inline void cross3(const double *a, const double *b, double *out)
{
    out[0] = a[1] * b[2] - a[2] * b[1];
    out[1] = a[2] * b[0] - a[0] * b[2];
    out[2] = a[0] * b[1] - a[1] * b[0];
}

inline double norm3(const double *a)
{
    return std::sqrt(dot3(a, a));
}

/// out = com + R v
inline void body_point(const Pose &pose, const double *v, double *out)
{
    const double *R = pose.rotation;
    out[0] = pose.com[0] + R[0] * v[0] + R[1] * v[1] + R[2] * v[2];
    out[1] = pose.com[1] + R[3] * v[0] + R[4] * v[1] + R[5] * v[2];
    out[2] = pose.com[2] + R[6] * v[0] + R[7] * v[1] + R[8] * v[2];
}

inline double wrap_difference(double value, double reference)
{
    const double diff = value - reference;
    return std::atan2(std::sin(diff), std::cos(diff));
}

/**
 * @brief The angle at the apex between the points p and q, and dE/dp,
 * dE/dq for E = 1/2 k (angle - angle0)^2, accumulated into gp and gq
 * (the apex gradient is -(gp + gq)).
 *
 * The angle is atan2(|a x b|, a . b) with a = p - apex, b = q - apex: the
 * same angle as acos of the clamped cosine, accurate near 0 and pi where
 * acos loses digits. dtheta/da = -n_a / |a| with n_a the unit vector
 * perpendicular to a in the plane of a and b, towards b, so
 * n_a = (b_hat - cos(theta) a_hat) / sin(theta); the product with
 * (theta - theta0) is formed as (theta - theta0) / sin(theta) times
 * (b_hat - cos a_hat), which stays finite as the pair straightens (the
 * lattice's rest angle is pi, where both factors vanish together and the
 * gradient is zero, as the symmetric difference of the energy is).
 * @return the energy of the term.
 */
inline double angle_term(const double *apex, const double *p, const double *q, double k, double angle0,
                         double *gp, double *gq)
{
    double a[3] = {p[0] - apex[0], p[1] - apex[1], p[2] - apex[2]};
    double b[3] = {q[0] - apex[0], q[1] - apex[1], q[2] - apex[2]};
    const double na = norm3(a);
    const double nb = norm3(b);
    if (na == 0.0 || nb == 0.0 || !std::isfinite(na) || !std::isfinite(nb))
    {
        return 0.5 * k * angle0 * angle0; // the Mesh energy reads the angle as 0
    }
    double axb[3];
    cross3(a, b, axb);
    const double sinTheta = norm3(axb) / (na * nb);
    const double cosTheta = dot3(a, b) / (na * nb);
    const double theta = std::atan2(norm3(axb), dot3(a, b));
    const double delta = theta - angle0;
    const double energy = 0.5 * k * delta * delta;
    if (sinTheta < 1.0e-12)
    {
        return energy;
    }
    const double factor = k * delta / sinTheta;
    for (int d = 0; d < 3; d++)
    {
        const double ah = a[d] / na;
        const double bh = b[d] / nb;
        // dE/da = -factor (b_hat - cos a_hat) / |a|, dE/db = -factor (a_hat - cos b_hat) / |b|
        gp[d] += -factor * (bh - cosTheta * ah) / na;
        gq[d] += -factor * (ah - cosTheta * bh) / nb;
    }
    return energy;
}

/**
 * @brief The torsion of p1-p2-p3-p4 as Mesh's safe_dihedral() defines it
 * (atan2(((n1 x b2) . n2) / |b2|, n1 . n2), b1 = p2 - p1, b2 = p3 - p2,
 * b3 = p4 - p3, n1 = b1 x b2, n2 = b2 x b3) and its gradients.
 *
 * That value is minus the usual IUPAC dihedral, so the end-point gradients
 * are the negatives of Blondel and Karplus (1996):
 * dphi/dp1 = +|b2| n1 / |n1|^2, dphi/dp4 = -|b2| n2 / |n2|^2, and then
 * dphi/dp2 = -(1 + s12) dphi/dp1 + s32 dphi/dp4 and
 * dphi/dp3 = -(1 + s32) dphi/dp4 + s12 dphi/dp1 with s12 = b1.b2 / |b2|^2,
 * s32 = b3.b2 / |b2|^2 (their sum is zero: a translation leaves phi).
 * @return the torsion; the gradients are written (not accumulated); zero
 * when the dihedral is undefined (collinear points), where the Mesh energy
 * reads the angle as 0.
 */
inline double dihedral(const double *p1, const double *p2, const double *p3, const double *p4,
                       double *g1, double *g2, double *g3, double *g4)
{
    double b1[3], b2[3], b3[3], n1[3], n2[3], m[3];
    for (int d = 0; d < 3; d++)
    {
        b1[d] = p2[d] - p1[d];
        b2[d] = p3[d] - p2[d];
        b3[d] = p4[d] - p3[d];
        g1[d] = g2[d] = g3[d] = g4[d] = 0.0;
    }
    cross3(b1, b2, n1);
    cross3(b2, b3, n2);
    const double n1sq = dot3(n1, n1);
    const double n2sq = dot3(n2, n2);
    const double b2n = norm3(b2);
    if (n1sq == 0.0 || n2sq == 0.0 || b2n == 0.0 || !std::isfinite(n1sq) || !std::isfinite(n2sq) ||
        !std::isfinite(b2n))
    {
        return 0.0;
    }
    cross3(n1, b2, m);
    const double y = dot3(m, n2) / b2n;
    const double x = dot3(n1, n2);
    const double phi = std::atan2(y, x);
    const double s12 = dot3(b1, b2) / (b2n * b2n);
    const double s32 = dot3(b3, b2) / (b2n * b2n);
    for (int d = 0; d < 3; d++)
    {
        g1[d] = b2n * n1[d] / n1sq;
        g4[d] = -b2n * n2[d] / n2sq;
    }
    for (int d = 0; d < 3; d++)
    {
        g2[d] = -(1.0 + s12) * g1[d] + s32 * g4[d];
        g3[d] = -(1.0 + s32) * g4[d] + s12 * g1[d];
    }
    return phi;
}

/**
 * @brief Energy of one interaction, with the force on each COM and the
 * torque about each COM accumulated into force1/2 and torque1/2.
 */
inline double evaluate(const Term &term, const Pose &pose1, const Pose &pose2, const Stiffness &k,
                       double *force1, double *force2, double *torque1, double *torque2)
{
    double i1[3], i2[3];
    body_point(pose1, term.local1, i1);
    body_point(pose2, term.local2, i2);
    const double *c1 = pose1.com;
    const double *c2 = pose2.com;
    // Point gradients: COMs, interfaces, reference points.
    double gc1[3] = {0, 0, 0}, gc2[3] = {0, 0, 0}, gi1[3] = {0, 0, 0}, gi2[3] = {0, 0, 0};
    double gr1[3] = {0, 0, 0}, gr2[3] = {0, 0, 0};
    double energy = 0.0;

    // sigma: the interface-interface distance.
    double s[3] = {i2[0] - i1[0], i2[1] - i1[1], i2[2] - i1[2]};
    const double sigma = norm3(s);
    if (!std::isfinite(sigma))
    {
        return 0.0;
    }
    const double sigmaDelta = sigma - term.sigma0;
    energy += 0.5 * k.kSigma * sigmaDelta * sigmaDelta;
    if (sigma > 0.0)
    {
        const double f = k.kSigma * sigmaDelta / sigma;
        for (int d = 0; d < 3; d++)
        {
            gi2[d] += f * s[d];
            gi1[d] -= f * s[d];
        }
    }

    // theta1 at interface 1 between COM 1 and interface 2; theta2 likewise.
    {
        double gp[3] = {0, 0, 0}, gq[3] = {0, 0, 0};
        energy += angle_term(i1, c1, i2, k.kTheta, term.theta10, gp, gq);
        for (int d = 0; d < 3; d++)
        {
            gc1[d] += gp[d];
            gi2[d] += gq[d];
            gi1[d] -= gp[d] + gq[d];
        }
    }
    {
        double gp[3] = {0, 0, 0}, gq[3] = {0, 0, 0};
        energy += angle_term(i2, c2, i1, k.kTheta, term.theta20, gp, gq);
        for (int d = 0; d < 3; d++)
        {
            gc2[d] += gp[d];
            gi1[d] += gq[d];
            gi2[d] -= gp[d] + gq[d];
        }
    }

    // The torsion terms.
    if (k.idealized)
    {
        if (term.hasReference)
        {
            double r1[3], r2[3], g1[3], g2[3], g3[3], g4[3];
            body_point(pose1, term.reference1, r1);
            body_point(pose2, term.reference2, r2);
            const double omega = dihedral(r1, c1, c2, r2, g1, g2, g3, g4);
            const double delta = wrap_difference(omega, term.omega0);
            energy += 0.5 * k.kOmega * delta * delta;
            const double f = k.kOmega * delta;
            for (int d = 0; d < 3; d++)
            {
                gr1[d] += f * g1[d];
                gc1[d] += f * g2[d];
                gc2[d] += f * g3[d];
                gr2[d] += f * g4[d];
            }
        }
    }
    else
    {
        double g1[3], g2[3], g3[3], g4[3];
        const double torsion = dihedral(c1, i1, i2, c2, g1, g2, g3, g4);
        const double d1 = wrap_difference(torsion, term.phi10);
        const double d2 = wrap_difference(torsion, term.phi20);
        const double d3 = wrap_difference(torsion, term.omega0);
        energy += 0.5 * k.kPhi * (d1 * d1 + d2 * d2) + 0.5 * k.kOmega * d3 * d3;
        const double f = k.kPhi * (d1 + d2) + k.kOmega * d3;
        for (int d = 0; d < 3; d++)
        {
            gc1[d] += f * g1[d];
            gi1[d] += f * g2[d];
            gi2[d] += f * g3[d];
            gc2[d] += f * g4[d];
        }
    }

    // Generalized forces: every point of a subunit translates with its COM
    // and turns about it.
    double lever[3], t[3];
    for (int d = 0; d < 3; d++)
    {
        force1[d] -= gc1[d] + gi1[d] + gr1[d];
        force2[d] -= gc2[d] + gi2[d] + gr2[d];
    }
    for (int d = 0; d < 3; d++)
    {
        lever[d] = i1[d] - c1[d];
    }
    cross3(lever, gi1, t);
    for (int d = 0; d < 3; d++)
    {
        torque1[d] -= t[d];
        lever[d] = i2[d] - c2[d];
    }
    cross3(lever, gi2, t);
    for (int d = 0; d < 3; d++)
    {
        torque2[d] -= t[d];
    }
    if (k.idealized && term.hasReference)
    {
        double r[3];
        body_point(pose1, term.reference1, r);
        for (int d = 0; d < 3; d++)
        {
            lever[d] = r[d] - c1[d];
        }
        cross3(lever, gr1, t);
        for (int d = 0; d < 3; d++)
        {
            torque1[d] -= t[d];
        }
        body_point(pose2, term.reference2, r);
        for (int d = 0; d < 3; d++)
        {
            lever[d] = r[d] - c2[d];
        }
        cross3(lever, gr2, t);
        for (int d = 0; d < 3; d++)
        {
            torque2[d] -= t[d];
        }
    }
    return energy;
}

} // namespace lattice_kernel
