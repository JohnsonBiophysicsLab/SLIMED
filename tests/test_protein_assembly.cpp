#include "test_protein_assembly.hpp"
#include "test_one_thread.hpp"

#include <cerrno>
#include <functional>
#include <random>
#include <cstring>
#include <ftw.h>
#include <unistd.h>

/**
 * The protein assembly grows the scaffolding lattice one monomer at a time
 * during the dynamics. What can go wrong, and the test for each: the keys
 * might not parse; the lattice might be read, bonded or oriented wrongly;
 * the growth might skip a monomer or add one that is not bonded to the
 * cluster; the bonded mode's placement might not reproduce the lattice, or
 * its forces might not restore it; the rigid mode might not translate as one
 * body; the Metropolis test might accept or refuse the wrong thing; and the
 * harmonic bond might, as it did before this feature, never reach the
 * Brownian step. The driver is exercised end to end on a tiny sheet.
 *
 * @see docs/protein_assembly.md
 */

namespace
{

const char *const kSample25 = "data/sample_csv/GagR50S_25.csv";

/// A clamped 60 nm sheet under the per-vertex boundary, lifted to z = 10 as
/// the driver lifts the generated sheet.
void configure_sheet(Param &param)
{
    param.VERBOSE_MODE = false;
    param.sideX = 60.0;
    param.sideY = 60.0;
    param.lFace = 5.0;
    param.kCurv = 83.4;
    param.KBT = 4.17;
    param.uSurf = 250.0;
    param.uVol = 0.0;
    param.isGlobalConstraint = true;
    param.usingRpi = false;
    param.randomSeed = 20261102u;
    param.timeStep = 1.0e-3;
    param.diffConst = 1.0;
    param.surfaceSolver = "iterative";
    param.boundaryCondition = BoundaryType::Mixed;
    param.boundaryConditionX = BoundaryType::Fixed;
    param.boundaryConditionY = BoundaryType::Fixed;
    param.fixedBoundaryRings = 2;
    param.scaffoldingFileName = kSample25;
    param.proteinAssemblyEnabled = true;
    param.proteinAssemblyFirstMonomer = 0;
    param.proteinAssemblyAddInterval = 1;
    param.proteinAssemblySelection = "ordered";
    param.gagKsigma = 100.0;
    param.gagKtheta = 100.0;
    param.gagKphi = 100.0;
    param.gagKomega = 100.0;
    param.gagFiniteDifferenceStep = 1.0e-4;
}

struct Fixture
{
    Param param;
    std::unique_ptr<DynamicMesh> mesh;
    std::unique_ptr<ProteinAssembly> assembly;

    explicit Fixture(const std::string &mode, const std::function<void(Param &)> &configure = {})
    {
        configure_sheet(param);
        param.proteinAssemblyMode = mode;
        if (configure)
        {
            configure(param);
        }
        mesh.reset(new DynamicMesh(param));
        setup_mesh_from_parameters(*mesh);
        for (Vertex &vertex : mesh->vertices)
        {
            vertex.coord.set(2, 0, 10.0);
        }
        assembly.reset(new ProteinAssembly(*mesh));
        assembly->setup();
        mesh->calculate_element_area_volume();
        mesh->sum_membrane_area_and_volume(mesh->param.area0, mesh->param.vol0);
        mesh->param.vol0 = 0.0;
        mesh->update_previous_coord_for_vertex();
        mesh->update_reference_coord_from_previous_coord();
        mesh->Compute_Energy_And_Force();
        mesh->update_previous_force_for_vertex();
        mesh->update_vertices_mat_with_vector();
        mesh->apply_mesh_to_surface();
    }

    /// Add every remaining monomer, one per iteration, without relaxing.
    void grow_all()
    {
        int iteration = 1;
        while (!assembly->complete() && iteration < 10 * assembly->monomer_count())
        {
            if (assembly->addition_due(iteration))
            {
                assembly->attempt_addition(iteration);
            }
            iteration++;
        }
    }
};

bool bonded_to_earlier(const ProteinAssembly &assembly, std::size_t k)
{
    const int monomer = assembly.addOrder[k];
    for (std::size_t earlier = 0; earlier < k; earlier++)
    {
        const int other = assembly.addOrder[earlier];
        const std::vector<int> &adjacency = assembly.bonds[monomer];
        if (std::find(adjacency.begin(), adjacency.end(), other) != adjacency.end())
        {
            return true;
        }
    }
    return false;
}

class ScratchDirectory
{
public:
    ScratchDirectory()
    {
        char buffer[64];
        std::strcpy(buffer, "/tmp/slimed_assembly_XXXXXX");
        if (mkdtemp(buffer) == nullptr)
        {
            throw std::runtime_error(std::string("mkdtemp failed: ") + std::strerror(errno));
        }
        path_ = buffer;
        char cwd[4096];
        if (getcwd(cwd, sizeof(cwd)) == nullptr)
        {
            throw std::runtime_error("getcwd failed");
        }
        original_ = cwd;
        if (chdir(path_.c_str()) != 0)
        {
            throw std::runtime_error("chdir into the scratch directory failed");
        }
    }
    ~ScratchDirectory()
    {
        if (chdir(original_.c_str()) != 0)
        {
            std::perror("chdir back");
        }
        nftw(path_.c_str(), remove_entry, 16, FTW_DEPTH | FTW_PHYS);
    }
    const std::string &path() const { return path_; }
    const std::string &original() const { return original_; }

private:
    static int remove_entry(const char *path, const struct stat *, int, struct FTW *)
    {
        return std::remove(path);
    }
    std::string path_;
    std::string original_;
};

int count_lines(const std::string &path)
{
    std::ifstream in(path);
    int lines = 0;
    std::string line;
    while (std::getline(in, line))
    {
        if (!line.empty())
        {
            lines++;
        }
    }
    return lines;
}

} // namespace

TEST(ProteinAssembly, TheParameterKeysParse)
{
    Param param;
    EXPECT_TRUE(import_kv_string("proteinAssemblyEnabled", "true", param));
    EXPECT_TRUE(import_kv_string("proteinAssemblyMode", "bonded", param));
    EXPECT_TRUE(import_kv_string("proteinAssemblyFirstMonomer", "3", param));
    EXPECT_TRUE(import_kv_string("proteinAssemblyAddInterval", "250", param));
    EXPECT_TRUE(import_kv_string("proteinAssemblyStartIteration", "100", param));
    EXPECT_TRUE(import_kv_string("proteinAssemblySelection", "nearest", param));
    EXPECT_TRUE(import_kv_string("proteinAssemblyBondCutoff", "6.0", param));
    EXPECT_TRUE(import_kv_string("proteinAssemblyAcceptance", "metropolis", param));
    EXPECT_TRUE(import_kv_string("proteinAssemblyBindingEnergy", "-20.0", param));
    EXPECT_TRUE(import_kv_string("proteinAssemblyCenterX", "1.5", param));
    EXPECT_TRUE(import_kv_string("proteinAssemblyCenterY", "-2.5", param));
    EXPECT_TRUE(import_kv_string("proteinAssemblyMobility", "0.2", param));
    EXPECT_TRUE(import_kv_string("proteinAssemblyRotationalMobility", "0.02", param));
    EXPECT_TRUE(import_kv_string("proteinAssemblyPropagateInterval", "5", param));
    EXPECT_TRUE(import_kv_string("proteinAssemblyPropagateSubsteps", "4", param));
    EXPECT_TRUE(import_kv_string("proteinAssemblyInterfaceDistance", "1.25", param));
    EXPECT_TRUE(import_kv_string("proteinAssemblyRebindInterval", "50", param));
    EXPECT_TRUE(import_kv_string("scaffoldingBondSigned", "false", param));
    EXPECT_TRUE(import_kv_string("proteinAssemblyLatticeForces", "finite-difference", param));
    EXPECT_TRUE(import_kv_string("proteinAssemblyLatticeIntegrator", "implicit", param));
    EXPECT_EQ(param.proteinAssemblyLatticeForces, "finite-difference");
    EXPECT_EQ(param.proteinAssemblyLatticeIntegrator, "implicit");
    EXPECT_TRUE(import_kv_string("proteinAssemblyImplicitTolerance", "1e-5", param));
    EXPECT_DOUBLE_EQ(param.proteinAssemblyImplicitTolerance, 1.0e-5);
    EXPECT_EQ(param.proteinAssemblyRebindInterval, 50);
    EXPECT_FALSE(param.scaffoldingBondSigned);
    EXPECT_TRUE(import_kv_string("scaffoldingBondLength", "8.0", param));
    EXPECT_TRUE(import_kv_string("scaffoldingSpringConstant", "12.0", param));
    EXPECT_TRUE(param.proteinAssemblyEnabled);
    EXPECT_EQ(param.proteinAssemblyMode, "bonded");
    EXPECT_EQ(param.proteinAssemblyFirstMonomer, 3);
    EXPECT_EQ(param.proteinAssemblyAddInterval, 250);
    EXPECT_EQ(param.proteinAssemblyStartIteration, 100);
    EXPECT_EQ(param.proteinAssemblySelection, "nearest");
    EXPECT_DOUBLE_EQ(param.proteinAssemblyBondCutoff, 6.0);
    EXPECT_EQ(param.proteinAssemblyAcceptance, "metropolis");
    EXPECT_DOUBLE_EQ(param.proteinAssemblyBindingEnergy, -20.0);
    EXPECT_DOUBLE_EQ(param.proteinAssemblyCenterX, 1.5);
    EXPECT_DOUBLE_EQ(param.proteinAssemblyCenterY, -2.5);
    EXPECT_DOUBLE_EQ(param.proteinAssemblyMobility, 0.2);
    EXPECT_DOUBLE_EQ(param.proteinAssemblyRotationalMobility, 0.02);
    EXPECT_EQ(param.proteinAssemblyPropagateInterval, 5);
    EXPECT_EQ(param.proteinAssemblyPropagateSubsteps, 4);
    EXPECT_DOUBLE_EQ(param.proteinAssemblyInterfaceDistance, 1.25);
    EXPECT_DOUBLE_EQ(param.lbond, 8.0);
    EXPECT_DOUBLE_EQ(param.springConst, 12.0);
}

TEST(ProteinAssembly, TheSampleLatticeIsReadBondedAndOriented)
{
    Fixture f("rigid");
    const ProteinAssembly &assembly = *f.assembly;
    EXPECT_EQ(assembly.monomer_count(), 25);
    // The sample lattices lie on a sphere of radius 50 nm.
    EXPECT_NEAR(assembly.sphereRadius, 50.0, 0.5);
    // 56 pairs within 1.5 times the shortest pair distance (5.8 nm); the
    // next pair distance in the file is 7.3 nm.
    EXPECT_NEAR(assembly.bondCutoff, 1.5 * 3.8885, 0.01);
    int nBonds = 0;
    for (const std::vector<int> &adjacency : assembly.bonds)
    {
        nBonds += static_cast<int>(adjacency.size());
    }
    EXPECT_EQ(nBonds / 2, 56);
    // The seed sits lbond below the membrane at the centre, with its normal
    // along +z, and the rest of the sphere below its tangent plane.
    ASSERT_EQ(assembly.active_count(), 1);
    EXPECT_EQ(assembly.seedMonomer, 0);
    const Matrix &seed = assembly.position(0);
    EXPECT_NEAR(seed(0, 0), 0.0, 1e-12);
    EXPECT_NEAR(seed(1, 0), 0.0, 1e-12);
    EXPECT_NEAR(seed(2, 0), 10.0 - f.param.lbond, 1e-12);
    const Matrix n0 = assembly.normal(0);
    EXPECT_NEAR(n0(2, 0), 1.0, 1e-12);
    for (int i = 0; i < assembly.monomer_count(); i++)
    {
        EXPECT_LE(assembly.position(i)(2, 0), seed(2, 0) + 1e-9) << "monomer " << i;
        EXPECT_TRUE(assembly.is_active(i) == (i == 0));
    }
    // Only the seed is bonded to the membrane, to the vertex at the centre.
    const std::vector<int> &correspondence = f.param.scaffoldingPoints_correspondingVertexIndex;
    ASSERT_EQ(correspondence.size(), 25u);
    EXPECT_GE(correspondence[0], 0);
    const Vertex &bonded = f.mesh->vertices[correspondence[0]];
    EXPECT_NEAR(bonded.coord(0, 0), 0.0, 1e-9);
    EXPECT_NEAR(bonded.coord(1, 0), 0.0, 1e-9);
    for (int i = 1; i < 25; i++)
    {
        EXPECT_EQ(correspondence[i], -1);
    }
    // The bond is at its rest length, so it exerts no force.
    EXPECT_NEAR(f.param.energy.energyHarmonicBond, 0.0, 1e-12);
}

TEST(ProteinAssembly, RigidGrowthAddsEveryMonomerBondedToTheCluster)
{
    Fixture f("rigid");
    f.grow_all();
    const ProteinAssembly &assembly = *f.assembly;
    EXPECT_TRUE(assembly.complete());
    EXPECT_EQ(assembly.accepted, 24);
    EXPECT_EQ(assembly.rejected, 0);
    ASSERT_EQ(assembly.addOrder.size(), 25u);
    for (std::size_t k = 1; k < assembly.addOrder.size(); k++)
    {
        EXPECT_TRUE(bonded_to_earlier(assembly, k)) << "monomer " << assembly.addOrder[k];
    }
    // Nothing moved: every monomer is where the lattice as read puts it.
    for (int i = 0; i < 25; i++)
    {
        for (int axis = 0; axis < 3; axis++)
        {
            EXPECT_NEAR(assembly.position(i)(axis, 0), assembly.referencePoints[i](axis, 0), 1e-12);
        }
        EXPECT_GE(f.param.scaffoldingPoints_correspondingVertexIndex[i], 0);
    }
}

TEST(ProteinAssembly, BondedPlacementReproducesTheLatticeAtZeroEnergy)
{
    Fixture f("bonded");
    EXPECT_TRUE(f.param.isIdealizedProteinLatticeEnergyIncluded);
    EXPECT_EQ(f.mesh->gagInteractions.size(), 56u);
    f.grow_all();
    ProteinAssembly &assembly = *f.assembly;
    ASSERT_TRUE(assembly.complete());
    for (int i = 0; i < 25; i++)
    {
        for (int axis = 0; axis < 3; axis++)
        {
            EXPECT_NEAR(assembly.position(i)(axis, 0), assembly.referencePoints[i](axis, 0), 1e-9) << "monomer " << i;
        }
    }
    EXPECT_NEAR(assembly.lattice_energy(), 0.0, 1e-9);
    // And the reference angles are the lattice's: every interaction's
    // theta is pi (interfaces along the bond) and the lattice force on
    // every subunit vanishes.
    for (const Mesh::GagInteraction &interaction : f.mesh->gagInteractions)
    {
        // acos near -1 is only accurate to the square root of rounding.
        EXPECT_NEAR(interaction.assocAngles[0], M_PI, 1e-6);
        EXPECT_NEAR(interaction.assocAngles[1], M_PI, 1e-6);
        EXPECT_GT(interaction.expectedSigma, 0.0);
    }
    std::vector<Matrix> forces;
    std::vector<Matrix> torques;
    assembly.lattice_forces(forces, torques);
    for (int i = 0; i < 25; i++)
    {
        EXPECT_NEAR(forces[i].calculate_norm(), 0.0, 1e-5) << "monomer " << i;
        EXPECT_NEAR(torques[i].calculate_norm(), 0.0, 1e-5) << "monomer " << i;
    }
    // Pull one monomer along a bond: the lattice pulls it back, and its
    // partner the other way.
    const int monomer = 0;
    const int partner = assembly.bonds[monomer].front();
    Matrix along = assembly.position(partner) - assembly.position(monomer);
    along /= along.calculate_norm();
    f.param.scaffoldingPoints[monomer] += 0.5 * along;
    EXPECT_GT(assembly.lattice_energy(), 1.0);
    assembly.lattice_forces(forces, torques);
    EXPECT_LT(dot_col(forces[monomer], along), -1.0);
    EXPECT_GT(dot_col(forces[partner], along), 0.1);
}

TEST(ProteinAssembly, BondedRelaxationRestoresAStretchedBond)
{
    Fixture f("bonded");
    f.param.proteinAssemblyMobility = 0.5;
    f.param.proteinAssemblyRotationalMobility = 0.05;
    f.param.proteinAssemblyPropagateSubsteps = 1;
    f.grow_all();
    ProteinAssembly &assembly = *f.assembly;
    const int monomer = 0;
    const int partner = assembly.bonds[monomer].front();
    Matrix along = assembly.position(partner) - assembly.position(monomer);
    along /= along.calculate_norm();
    f.param.scaffoldingPoints[monomer] += 0.3 * along;
    assembly.refresh_bond_forces();
    const double before = assembly.lattice_energy();
    for (int iteration = 1; iteration <= 500; iteration++)
    {
        assembly.relax(iteration);
    }
    EXPECT_LT(assembly.lattice_energy(), 0.1 * before);
}

TEST(ProteinAssembly, AStiffLatticeRelaxesStablyWithTheSubstepsItNeeds)
{
    // Grown with relaxation between additions and no membrane bond, the
    // lattice must stay at its reference: it starts there, nothing pulls on
    // it, and a relaxation that leaves it is one that is unstable. Four
    // substeps did not hold a 109-mer at these stiffnesses (3000 kT of
    // strain); the count the stiffness asks for does.
    Fixture f("bonded");
    f.param.springConst = 0.0;
    f.param.gagKsigma = 1000.0;
    f.param.gagKtheta = 10000.0;
    f.param.gagKomega = 10000.0;
    f.param.proteinAssemblyPropagateSubsteps = 1;
    ProteinAssembly &assembly = *f.assembly;
    assembly.relaxationSubsteps = std::max(1, assembly.relaxation_substeps());
    EXPECT_GE(assembly.relaxationSubsteps, 8);
    int iteration = 1;
    while (!assembly.complete())
    {
        assembly.attempt_addition(iteration);
        for (int k = 0; k < 20; k++)
        {
            assembly.relax(iteration + 1 + k);
        }
        iteration += 21;
        ASSERT_LT(assembly.lattice_energy(), 1.0e-3) << "after " << assembly.active_count() << " monomers";
    }
    // A stretched bond still relaxes back at that count.
    const int monomer = 0;
    const int partner = assembly.bonds[monomer].front();
    Matrix along = assembly.position(partner) - assembly.position(monomer);
    along /= along.calculate_norm();
    f.param.scaffoldingPoints[monomer] += 0.2 * along;
    assembly.refresh_bond_forces();
    const double before = assembly.lattice_energy();
    EXPECT_GT(before, 10.0);
    for (int k = 0; k < 200; k++)
    {
        assembly.relax(iteration + k);
    }
    EXPECT_LT(assembly.lattice_energy(), 0.05 * before);
}

namespace
{
/// Rot(axis, angle) by Rodrigues' formula (the source's helper is file-local).
Matrix test_rotation(const Matrix &axisIn, double angle)
{
    Matrix axis(axisIn);
    axis /= axis.calculate_norm();
    const double x = axis(0, 0), y = axis(1, 0), z = axis(2, 0);
    const double c = std::cos(angle), s = std::sin(angle), t = 1.0 - c;
    Matrix rot(3, 3, true);
    rot.set(0, 0, c + x * x * t);
    rot.set(0, 1, x * y * t - z * s);
    rot.set(0, 2, x * z * t + y * s);
    rot.set(1, 0, y * x * t + z * s);
    rot.set(1, 1, c + y * y * t);
    rot.set(1, 2, y * z * t - x * s);
    rot.set(2, 0, z * x * t - y * s);
    rot.set(2, 1, z * y * t + x * s);
    rot.set(2, 2, c + z * z * t);
    return rot;
}

/// Knock every assembled subunit off the lattice a little, deterministically.
void perturb_lattice(Fixture &f, double shift, double turn)
{
    std::mt19937_64 rng(7);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    for (const int i : f.assembly->addOrder)
    {
        for (int d = 0; d < 3; d++)
        {
            f.param.scaffoldingPoints[i].set(d, 0, f.param.scaffoldingPoints[i](d, 0) + shift * u(rng));
        }
        Matrix axis(3, 1, true);
        for (int d = 0; d < 3; d++)
        {
            axis.set(d, 0, u(rng));
        }
        Mesh::GagSubunit &subunit = f.mesh->gagSubunits[i];
        subunit.rotation = test_rotation(axis, turn * std::abs(u(rng))) * subunit.rotation;
    }
}

double max_abs_difference(const std::vector<Matrix> &a, const std::vector<Matrix> &b, double &scale)
{
    double worst = 0.0;
    scale = 0.0;
    for (std::size_t i = 0; i < a.size(); i++)
    {
        for (int d = 0; d < 3; d++)
        {
            worst = std::max(worst, std::abs(a[i](d, 0) - b[i](d, 0)));
            scale = std::max(scale, std::abs(b[i](d, 0)));
        }
    }
    return worst;
}
} // namespace

TEST(ProteinAssembly, AnalyticLatticeForcesMatchCentralDifferences)
{
    // The closed-form kernel against the differences it replaces, on a
    // strained lattice, in both torsion conventions, in energy, force and
    // torque. The differencing error at h = 1e-4 is about h^2 E''' ~ 1e-6
    // relative; the tolerance leaves room for it.
    for (const bool idealized : {true, false})
    {
        Fixture f("bonded", [](Param &p) {
            p.gagKsigma = 1000.0;
            p.gagKtheta = 10000.0;
            p.gagKomega = 10000.0;
            p.gagKphi = 5000.0;
        });
        f.param.isIdealizedProteinLatticeEnergyIncluded = idealized;
        f.param.isGagScaffoldingEnergyIncluded = !idealized; // the Mesh energy is off without one of the two
        f.grow_all();
        ASSERT_TRUE(f.assembly->complete());
        perturb_lattice(f, 0.3, 0.1);
        ProteinAssembly &assembly = *f.assembly;
        std::vector<Matrix> fAnalytic, tAnalytic, fDifference, tDifference;
        assembly.lattice_forces_analytic(fAnalytic, tAnalytic);
        assembly.lattice_forces_fd(fDifference, tDifference);
        double scale = 0.0;
        const double forceError = max_abs_difference(fAnalytic, fDifference, scale);
        EXPECT_GT(scale, 10.0) << "the perturbation did not strain the lattice";
        EXPECT_LT(forceError, 1.0e-5 * scale) << (idealized ? "idealized" : "torsion") << " force";
        const double torqueError = max_abs_difference(tAnalytic, tDifference, scale);
        EXPECT_GT(scale, 10.0);
        // The torsion COM1-interface1-interface2-COM2 is collinear on this
        // lattice (interfaces along the bonds) and nearly so after the
        // perturbation, so its differences at h = 1e-4 are the less exact
        // side of the comparison there (the kernel checks against its own
        // differences at h = 1e-6 to 1e-9).
        EXPECT_LT(torqueError, (idealized ? 1.0e-5 : 1.0e-4) * scale) << (idealized ? "idealized" : "torsion") << " torque";
        std::vector<double> generalized(6 * assembly.monomer_count(), 0.0);
        const double kernelEnergy = assembly.lattice_forces_at(assembly.poses(), generalized);
        // The Mesh's own routine, by the overload that never answers from
        // memory (lattice_energy() may hold the kernel's number).
        const double meshEnergy = f.mesh->calculate_gag_scaffolding_internal_energy(f.mesh->param.scaffoldingPoints);
        EXPECT_GT(meshEnergy, 1.0);
        EXPECT_NEAR(kernelEnergy, meshEnergy, 1.0e-9 * meshEnergy);
    }
}

TEST(ProteinAssembly, TheImplicitStepHoldsAStiffLatticeAtAnyMobility)
{
    // The same growth as AStiffLatticeRelaxesStablyWithTheSubstepsItNeeds,
    // at the physical mobility and a 20 ns step: mobility * k * dt is
    // about 120, where the explicit step would need 240 substeps. Backward
    // Euler takes one, and a stretched bond is back within a few steps.
    Fixture f("bonded", [](Param &p) {
        p.springConst = 0.0;
        p.gagKsigma = 1000.0;
        p.gagKtheta = 10000.0;
        p.gagKomega = 10000.0;
        p.timeStep = 0.02;
        p.proteinAssemblyMobility = 0.1;
        p.proteinAssemblyRotationalMobility = 0.01;
        p.proteinAssemblyLatticeIntegrator = "implicit";
    });
    ProteinAssembly &assembly = *f.assembly;
    EXPECT_EQ(assembly.relaxationSubsteps, 1);
    int iteration = 1;
    while (!assembly.complete())
    {
        assembly.attempt_addition(iteration);
        for (int k = 0; k < 3; k++)
        {
            assembly.relax(iteration + 1 + k);
        }
        iteration += 4;
        ASSERT_LT(assembly.lattice_energy(), 1.0e-3) << "after " << assembly.active_count() << " monomers";
    }
    const int monomer = 0;
    const int partner = assembly.bonds[monomer].front();
    Matrix along = assembly.position(partner) - assembly.position(monomer);
    along /= along.calculate_norm();
    f.param.scaffoldingPoints[monomer] += 0.2 * along;
    assembly.refresh_bond_forces();
    const double before = assembly.lattice_energy();
    EXPECT_GT(before, 10.0);
    for (int k = 0; k < 5; k++)
    {
        assembly.relax(iteration + k);
        EXPECT_LE(assembly.lattice_energy(), before * 1.001) << "step " << k;
    }
    EXPECT_LT(assembly.lattice_energy(), 0.01 * before);
    EXPECT_GE(assembly.lastSolverIterations, 1);
}

TEST(ProteinAssembly, AnInterfaceDistancePastHalfTheShortestBondIsRefused)
{
    // The sample lattice's shortest bond is 3.9 nm: interfaces 2 nm out
    // would cross.
    EXPECT_THROW(Fixture("bonded", [](Param &p) { p.proteinAssemblyInterfaceDistance = 2.0; }), std::runtime_error);
    EXPECT_NO_THROW(Fixture("bonded", [](Param &p) { p.proteinAssemblyInterfaceDistance = 1.9; }));
}

TEST(ProteinAssembly, TheImplicitStepCapParsesAndIsOffByDefault)
{
    Param param;
    EXPECT_EQ(param.proteinAssemblyImplicitMaxStep, 0.0);
    EXPECT_TRUE(import_kv_string("proteinAssemblyImplicitMaxStep", "0.1", param));
    EXPECT_DOUBLE_EQ(param.proteinAssemblyImplicitMaxStep, 0.1);
    EXPECT_THROW(import_kv_string("proteinAssemblyImplicitMaxStep", "-0.1", param), std::runtime_error);
    EXPECT_DOUBLE_EQ(param.proteinAssemblyImplicitMaxStep, 0.1);
}

namespace
{
/// The stiff implicit lattice of TheImplicitStepHoldsAStiffLatticeAtAnyMobility
/// with a cap on the step, fully grown.
std::unique_ptr<Fixture> grown_implicit_lattice(double cap)
{
    std::unique_ptr<Fixture> f(new Fixture("bonded", [cap](Param &p) {
        p.springConst = 0.0;
        p.gagKsigma = 1000.0;
        p.gagKtheta = 10000.0;
        p.gagKomega = 10000.0;
        p.timeStep = 0.02;
        p.proteinAssemblyMobility = 0.1;
        p.proteinAssemblyRotationalMobility = 0.01;
        p.proteinAssemblyLatticeIntegrator = "implicit";
        p.proteinAssemblyImplicitMaxStep = cap;
    }));
    f->grow_all();
    return f;
}

/// Pull monomer 0 away from its first bonded partner by `stretch` nm.
void stretch_first_bond(Fixture &f, double stretch)
{
    const int partner = f.assembly->bonds[0].front();
    Matrix along = f.assembly->position(partner) - f.assembly->position(0);
    along /= along.calculate_norm();
    f.param.scaffoldingPoints[0] += -stretch * along;
    f.assembly->refresh_bond_forces();
}
} // namespace

TEST(ProteinAssembly, ACappedImplicitStepStaysInsideTheCapAndStillRelaxes)
{
    // A bond stretched by 0.6 nm at gagKsigma = 1000: the uncapped solve
    // closes most of it in one step. With a 0.05 nm cap no subunit moves
    // further than that along any axis, or turns by more than
    // sqrt(3) cap / interface distance, the lattice energy falls every
    // step, and once the strain is gone the cap is no longer reached.
    const double cap = 0.05;
    std::unique_ptr<Fixture> f = grown_implicit_lattice(cap);
    ProteinAssembly &assembly = *f->assembly;
    ASSERT_TRUE(assembly.complete());
    stretch_first_bond(*f, 0.6);
    double energy = assembly.lattice_energy();
    const double start = energy;
    ASSERT_GT(start, 100.0);
    const double turnCap = std::sqrt(3.0) * cap / f->param.proteinAssemblyInterfaceDistance;
    int capped = 0;
    for (int step = 0; step < 60; step++)
    {
        const std::vector<Matrix> before = f->param.scaffoldingPoints;
        std::vector<Matrix> rotationBefore;
        for (const Mesh::GagSubunit &subunit : f->mesh->gagSubunits)
        {
            rotationBefore.push_back(subunit.rotation);
        }
        assembly.relax(1000 + step);
        capped += assembly.lastStepCapped ? 1 : 0;
        for (int i = 0; i < assembly.monomer_count(); i++)
        {
            for (int d = 0; d < 3; d++)
            {
                EXPECT_LE(std::abs(f->param.scaffoldingPoints[i](d, 0) - before[i](d, 0)), cap * (1.0 + 1e-9))
                    << "step " << step << " monomer " << i << " axis " << d;
            }
            // trace(R1 R0^T) = sum_ab R1(a, b) R0(a, b)
            const Matrix &after = f->mesh->gagSubunits[i].rotation;
            double trace = 0.0;
            for (int a = 0; a < 3; a++)
            {
                for (int b = 0; b < 3; b++)
                {
                    trace += after(a, b) * rotationBefore[i](a, b);
                }
            }
            const double cosine = 0.5 * (trace - 1.0);
            EXPECT_LE(std::acos(std::max(-1.0, std::min(1.0, cosine))), turnCap * (1.0 + 1e-6) + 1e-7)
                << "step " << step << " monomer " << i;
        }
        const double now = assembly.lattice_energy();
        // (down to the solver's floor, 1e-12 of the start, where it jitters)
        EXPECT_LE(now, energy * (1.0 + 1e-9) + 1.0e-9 * start) << "step " << step;
        energy = now;
    }
    EXPECT_GT(capped, 2);
    EXPECT_LT(capped, 60);
    EXPECT_FALSE(assembly.lastStepCapped);
    EXPECT_EQ(assembly.cappedSteps, capped);
    EXPECT_LT(energy, 1.0e-3 * start);

    // The uncapped step from the same start does exceed the cap, so the
    // bound above is the cap's doing.
    std::unique_ptr<Fixture> open = grown_implicit_lattice(0.0);
    stretch_first_bond(*open, 0.6);
    const std::vector<Matrix> before = open->param.scaffoldingPoints;
    open->assembly->relax(1000);
    double worst = 0.0;
    for (int i = 0; i < open->assembly->monomer_count(); i++)
    {
        for (int d = 0; d < 3; d++)
        {
            worst = std::max(worst, std::abs(open->param.scaffoldingPoints[i](d, 0) - before[i](d, 0)));
        }
    }
    EXPECT_GT(worst, 2.0 * cap);
    EXPECT_FALSE(open->assembly->lastStepCapped);
}

TEST(ProteinAssembly, ACapThatIsNotReachedLeavesTheImplicitStepBitIdentical)
{
    std::unique_ptr<Fixture> open = grown_implicit_lattice(0.0);
    std::unique_ptr<Fixture> wide = grown_implicit_lattice(5.0);
    for (Fixture *f : {open.get(), wide.get()})
    {
        stretch_first_bond(*f, 0.3);
        for (int step = 0; step < 3; step++)
        {
            f->assembly->relax(1000 + step);
        }
    }
    EXPECT_FALSE(wide->assembly->lastStepCapped);
    EXPECT_EQ(wide->assembly->cappedSteps, 0);
    for (int i = 0; i < open->assembly->monomer_count(); i++)
    {
        for (int d = 0; d < 3; d++)
        {
            EXPECT_EQ(open->param.scaffoldingPoints[i](d, 0), wide->param.scaffoldingPoints[i](d, 0)) << i << " " << d;
        }
    }
}

TEST(ProteinAssembly, TheImplicitStepAgreesWithAConvergedExplicitOne)
{
    // At mobility * k * dt ~ 0.03 both schemes are accurate to O(dt): the
    // backward and forward steps differ by about (mobility k dt)^2 / 2 of
    // the displacement, 5e-4 of 0.2 nm here, and the explicit side takes
    // 50 substeps as the reference. Same strained start, one relaxation
    // step each. (At mobility k dt = 0.12 the gap measured 1.9e-3 nm, as
    // that estimate gives.)
    auto configure = [](Param &p) {
        p.springConst = 0.0;
        p.gagKsigma = 1000.0;
        p.gagKtheta = 10000.0;
        p.gagKomega = 10000.0;
        p.timeStep = 1.0e-3;
        p.proteinAssemblyMobility = 5.0e-4;
        p.proteinAssemblyRotationalMobility = 5.0e-5;
    };
    Fixture explicitRun("bonded", [&](Param &p) {
        configure(p);
        p.proteinAssemblyPropagateSubsteps = 50;
    });
    Fixture implicitRun("bonded", [&](Param &p) {
        configure(p);
        p.proteinAssemblyLatticeIntegrator = "implicit";
    });
    for (Fixture *f : {&explicitRun, &implicitRun})
    {
        f->grow_all();
        ASSERT_TRUE(f->assembly->complete());
        perturb_lattice(*f, 0.2, 0.05);
        f->assembly->refresh_bond_forces();
        f->assembly->relax(1);
    }
    double worst = 0.0;
    for (int i = 0; i < explicitRun.assembly->monomer_count(); i++)
    {
        for (int d = 0; d < 3; d++)
        {
            worst = std::max(worst, std::abs(explicitRun.assembly->position(i)(d, 0) - implicitRun.assembly->position(i)(d, 0)));
        }
    }
    EXPECT_LT(worst, 5.0e-4);
    EXPECT_GT(worst, 1.0e-7) << "the two steps did not move the lattice";
    EXPECT_NEAR(explicitRun.assembly->lattice_energy(), implicitRun.assembly->lattice_energy(),
                0.02 * explicitRun.assembly->lattice_energy());
}

TEST(ProteinAssembly, RigidRelaxationTranslatesTheWholeLattice)
{
    // The test moves the one control point the seed is bonded to.
    Fixture f("rigid", [](Param &param) { param.scaffoldingBindingSite = "vertex"; });
    f.param.proteinAssemblyMobility = 0.1;
    ProteinAssembly &assembly = *f.assembly;
    // Push the lattice 2 nm down: the seed's bond is stretched and pulls
    // it back up, every monomer with it, assembled or not.
    const std::vector<Matrix> before = f.param.scaffoldingPoints;
    for (Matrix &point : f.param.scaffoldingPoints)
    {
        point.set(2, 0, point(2, 0) - 2.0);
    }
    assembly.refresh_bond_forces();
    EXPECT_GT(f.mesh->forceOnScaffoldingPoints[0](2, 0), 0.0);
    // The relaxation moves the lattice by the reactions of the forces the
    // membrane is driven with, whatever a later evaluation finds: lift the
    // bonded vertex back by 2 nm and evaluate again, as the driver does
    // after the Brownian step, and the lattice still takes the step of the
    // stretched bond.
    {
        const int vertex = f.param.scaffoldingPoints_correspondingVertexIndex[0];
        f.mesh->vertices[vertex].coord.set(2, 0, f.mesh->vertices[vertex].coord(2, 0) - 2.0);
        f.mesh->Compute_Energy_And_Force();
        EXPECT_NEAR(f.mesh->forceOnScaffoldingPoints[0](2, 0), 0.0, 1e-9);
    }
    assembly.relax(1);
    const Matrix shift = assembly.rigidTranslation;
    EXPECT_GT(shift(2, 0), 0.0);
    EXPECT_NEAR(shift(0, 0), 0.0, 1e-12);
    for (int i = 0; i < 25; i++)
    {
        for (int axis = 0; axis < 3; axis++)
        {
            const double expected = before[i](axis, 0) - (axis == 2 ? 2.0 : 0.0) + shift(axis, 0);
            EXPECT_NEAR(assembly.position(i)(axis, 0), expected, 1e-12);
        }
    }
    // mobility * F * dt, with F = k (2 nm) on the one bond.
    EXPECT_NEAR(shift(2, 0), 0.1 * f.param.springConst * 2.0 * f.param.timeStep, 1e-12);
}

TEST(ProteinAssembly, MetropolisRefusesAStrainedMonomerAndTakesAFavouredOne)
{
    {
        Fixture f("rigid");
        f.param.proteinAssemblyAcceptance = "metropolis";
        // A very stiff membrane bond: a rim monomer a nanometre below the
        // flat membrane's bond length costs hundreds of kT.
        f.param.springConst = 1.0e4;
        f.param.proteinAssemblyBindingEnergy = 0.0;
        ProteinAssembly &assembly = *f.assembly;
        for (int iteration = 1; iteration <= 20; iteration++)
        {
            assembly.attempt_addition(iteration);
        }
        EXPECT_EQ(assembly.attempts, 20);
        EXPECT_EQ(assembly.rejected, 20);
        EXPECT_EQ(assembly.active_count(), 1);
        EXPECT_GT(assembly.lastTrialEnergy, 100.0);
        EXPECT_LT(assembly.lastTrialProbability, 1e-6);
    }
    {
        Fixture f("rigid");
        f.param.proteinAssemblyAcceptance = "metropolis";
        f.param.springConst = 1.0e4;
        f.param.proteinAssemblyBindingEnergy = -1.0e9;
        ProteinAssembly &assembly = *f.assembly;
        for (int iteration = 1; iteration <= 5; iteration++)
        {
            assembly.attempt_addition(iteration);
        }
        EXPECT_EQ(assembly.accepted, 5);
        EXPECT_EQ(assembly.active_count(), 6);
        EXPECT_DOUBLE_EQ(assembly.lastTrialProbability, 1.0);
    }
}

TEST(ProteinAssembly, TheHarmonicBondReachesTheBrownianStep)
{
    Fixture f("rigid");
    // Stretch the seed's bond so it carries a force.
    f.param.scaffoldingPoints[0].set(2, 0, f.param.scaffoldingPoints[0](2, 0) - 2.0);
    f.mesh->Compute_Energy_And_Force();
    const int vertex = f.param.scaffoldingPoints_correspondingVertexIndex[0];
    ASSERT_GE(vertex, 0);
    const Vertex &v = f.mesh->vertices[vertex];
    // The membrane is pulled down towards the lattice.
    EXPECT_LT(v.force.forceHarmonicBond(2, 0), -1.0);
    Record record(10);
    DynamicModel model(*f.mesh, record);
    model.iteration = 0;
    f.mesh->apply_mesh_to_surface();
    model.next_step();
    // The nodal force the step was driven from carries the bond.
    const double expected =
        v.force.forceCurvature(2, 0) + v.force.forceArea(2, 0) + v.force.forceHarmonicBond(2, 0);
    EXPECT_NEAR(model.nodalForce(vertex, 2), expected, 1e-12);
}

TEST(ProteinAssembly, MonomersSharingAVertexPullOnItTogether)
{
    // The membrane must feel what the lattice feels. With 4 nm between
    // monomers and 5 nm between vertices several monomers share a vertex,
    // and the vertex's bond slot used to hold only the last one's force
    // while every monomer kept its own reaction; the dynamics drives the
    // membrane from that slot, so the pair was not action and reaction.
    Fixture f("rigid", [](Param &param) { param.scaffoldingBindingSite = "vertex"; });
    f.grow_all();
    // Stretch every bond.
    for (Matrix &point : f.param.scaffoldingPoints)
    {
        point.set(2, 0, point(2, 0) - 1.5);
    }
    f.mesh->set_scaffolding_vertices_correspondence();
    const std::vector<int> &correspondence = f.param.scaffoldingPoints_correspondingVertexIndex;
    std::vector<int> count(f.mesh->vertices.size(), 0);
    for (const int v : correspondence)
    {
        ASSERT_GE(v, 0);
        count[v]++;
    }
    int shared = 0;
    for (const int c : count)
    {
        shared += (c > 1) ? 1 : 0;
    }
    ASSERT_GT(shared, 0) << "the test needs a shared vertex";

    f.mesh->Compute_Energy_And_Force();
    for (int axis = 0; axis < 3; axis++)
    {
        double onVertices = 0.0;
        double onLattice = 0.0;
        for (const Vertex &vertex : f.mesh->vertices)
        {
            onVertices += vertex.force.forceHarmonicBond(axis, 0);
        }
        for (const Matrix &force : f.mesh->forceOnScaffoldingPoints)
        {
            onLattice += force(axis, 0);
        }
        EXPECT_NEAR(onVertices + onLattice, 0.0, 1e-9) << "axis " << axis;
        if (axis == 2)
        {
            EXPECT_LT(onVertices, -10.0); // the membrane is pulled down, by all 25 bonds
        }
    }
    // And the same after the refresh the assembly calls between evaluations.
    f.mesh->refresh_scaffolding_bond_forces();
    double onVertices = 0.0;
    double onLattice = 0.0;
    for (const Vertex &vertex : f.mesh->vertices)
    {
        onVertices += vertex.force.forceHarmonicBond(2, 0);
    }
    for (const Matrix &force : f.mesh->forceOnScaffoldingPoints)
    {
        onLattice += force(2, 0);
    }
    EXPECT_NEAR(onVertices + onLattice, 0.0, 1e-9);
}

TEST(ProteinAssembly, ADisconnectedLatticeIsRefused)
{
    Param param;
    configure_sheet(param);
    param.proteinAssemblyBondCutoff = 3.0; // below every pair distance
    DynamicMesh mesh(param);
    setup_mesh_from_parameters(mesh);
    ProteinAssembly assembly(mesh);
    EXPECT_THROW(assembly.setup(), std::runtime_error);
}

TEST(ProteinAssembly, TheDriverRunsAndLogsTheGrowth)
{
    ScratchDirectory scratch;
    const std::string repo = scratch.original();
    std::ofstream params("input.params");
    params << "boundaryType = Mixed\n"
              "boundaryTypeX = Fixed\n"
              "boundaryTypeY = Fixed\n"
              "fixedBoundaryRings = 2\n"
              "surfaceSolver = iterative\n"
              "lFace = 5.0\n"
              "isFlat = true\n"
              "sideX = 60.0\n"
              "sideY = 60.0\n"
              "kcMembraneBending = 83.4\n"
              "usMembraneStretching = 250.0\n"
              "uvVolumeConstraint = 0.0\n"
              "isGlobalConstraint = true\n"
              "setRelaxAreaToDefault = true\n"
              "KBT = 4.17\n"
              "maxIterations = 30\n"
              "timeStep = 0.001\n"
              "diffConst = 1.0\n"
              "meshpointOutput = true\n"
              "meshpointOutputInterval = 10\n"
              "usingRpi = false\n"
              "scaffoldingFileName = " << repo << "/data/sample_csv/GagR50S_25.csv\n"
              "proteinAssemblyEnabled = true\n"
              "proteinAssemblyMode = bonded\n"
              "proteinAssemblyFirstMonomer = 12\n"
              "proteinAssemblyAddInterval = 1\n"
              "proteinAssemblySelection = nearest\n"
              "gagKsigma = 100\n"
              "gagKtheta = 100\n"
              "gagKomega = 100\n"
              "VERBOSE_MODE = false\n";
    params.close();
    ASSERT_NO_THROW(run_dynamics_flat("input"));
    EXPECT_EQ(count_lines("inputassembly.csv"), 1 + 1 + 3); // header, frame 0, frames 10/20/30
    // The frame at iteration n records the proteins that drove step n, so
    // the additions of iterations 1 to n - 1: the header, one row for the
    // seed, and the frames at 10 (10 monomers), 20 (20) and 30 (25, complete
    // since iteration 24).
    EXPECT_EQ(count_lines("inputproteins.csv"), 1 + 1 + 10 + 20 + 25);
    std::ifstream energy("EnergyForce.csv");
    EXPECT_TRUE(energy.good());
}

TEST(ProteinAssembly, TheImplicitPreconditionerKeysParse)
{
    Param param;
    EXPECT_EQ(param.proteinAssemblyImplicitPreconditioner, "factor");
    EXPECT_EQ(param.proteinAssemblyImplicitMaxIterations, 200);
    EXPECT_TRUE(import_kv_string("proteinAssemblyImplicitPreconditioner", "none", param));
    EXPECT_EQ(param.proteinAssemblyImplicitPreconditioner, "none");
    EXPECT_THROW(import_kv_string("proteinAssemblyImplicitPreconditioner", "jacobi", param), std::runtime_error);
    EXPECT_EQ(param.proteinAssemblyImplicitPreconditioner, "none");
    EXPECT_TRUE(import_kv_string("proteinAssemblyImplicitRefreshIterations", "25", param));
    EXPECT_EQ(param.proteinAssemblyImplicitRefreshIterations, 25);
    EXPECT_THROW(import_kv_string("proteinAssemblyImplicitRefreshIterations", "-1", param), std::runtime_error);
    EXPECT_TRUE(import_kv_string("proteinAssemblyImplicitMaxIterations", "500", param));
    EXPECT_EQ(param.proteinAssemblyImplicitMaxIterations, 500);
    EXPECT_THROW(import_kv_string("proteinAssemblyImplicitMaxIterations", "0", param), std::runtime_error);
    EXPECT_EQ(param.proteinAssemblyImplicitMaxIterations, 500);
}

namespace
{
/// A fully grown, strained, stiff lattice under the implicit step at
/// mobility * k * dt of about 60, with the given preconditioner and a tight
/// tolerance so that two solvers can be compared digit by digit.
std::unique_ptr<Fixture> strained_implicit_lattice(const std::string &preconditioner, double tolerance = 1.0e-11,
                                                   int maxIterations = 2000, int newtonIterations = 1)
{
    std::unique_ptr<Fixture> f(new Fixture("bonded", [&](Param &p) {
        p.springConst = 0.0;
        p.gagKsigma = 1000.0;
        p.gagKtheta = 10000.0;
        p.gagKomega = 10000.0;
        p.timeStep = 0.06;
        p.proteinAssemblyMobility = 0.1;
        p.proteinAssemblyRotationalMobility = 0.01;
        p.proteinAssemblyLatticeIntegrator = "implicit";
        p.proteinAssemblyImplicitTolerance = tolerance;
        p.proteinAssemblyImplicitMaxIterations = maxIterations;
        p.proteinAssemblyImplicitNewtonIterations = newtonIterations;
        p.proteinAssemblyImplicitPreconditioner = preconditioner;
    }));
    f->grow_all();
    perturb_lattice(*f, 0.02, 0.01);
    f->assembly->refresh_bond_forces();
    return f;
}
} // namespace

namespace
{
/// Largest displacement of the first lattice from the start, and largest
/// difference between the two lattices (positions in nm, rotation entries).
void compare_lattices(const Fixture &first, const Fixture &second, const std::vector<Matrix> &start, double &moved,
                      double &apart)
{
    moved = 0.0;
    apart = 0.0;
    for (int i = 0; i < first.assembly->monomer_count(); i++)
    {
        for (int d = 0; d < 3; d++)
        {
            moved = std::max(moved, std::abs(first.assembly->position(i)(d, 0) - start[i](d, 0)));
            apart = std::max(apart, std::abs(first.assembly->position(i)(d, 0) - second.assembly->position(i)(d, 0)));
        }
        const Matrix &R1 = first.mesh->gagSubunits[i].rotation;
        const Matrix &R2 = second.mesh->gagSubunits[i].rotation;
        for (int r = 0; r < 3; r++)
        {
            for (int c = 0; c < 3; c++)
            {
                apart = std::max(apart, std::abs(R1(r, c) - R2(r, c)));
            }
        }
    }
}
} // namespace

TEST(ProteinAssembly, ThePreconditionedImplicitStepIsTheSameStepInFewerIterations)
{
    // Newton iterated to convergence: both solvers reach the one
    // backward-Euler step, whatever they do on the way.
    std::unique_ptr<Fixture> plain = strained_implicit_lattice("none", 1.0e-11, 2000, 12);
    std::unique_ptr<Fixture> factored = strained_implicit_lattice("factor", 1.0e-11, 2000, 12);
    ASSERT_TRUE(plain->assembly->complete());
    const std::vector<Matrix> start = plain->param.scaffoldingPoints;
    plain->assembly->relax(1);
    factored->assembly->relax(1);
    EXPECT_EQ(plain->assembly->factorBuilds, 0);
    EXPECT_EQ(factored->assembly->factorBuilds, 1);
    EXPECT_EQ(plain->assembly->solverCeilingHits, 0);
    EXPECT_EQ(factored->assembly->solverCeilingHits, 0);
    EXPECT_EQ(factored->assembly->negativeCurvatureStops, 0);
    EXPECT_LT(plain->assembly->lastNewtonIterations, 12);
    EXPECT_LT(factored->assembly->lastNewtonIterations, 12);
    double moved = 0.0;
    double apart = 0.0;
    compare_lattices(*plain, *factored, start, moved, apart);
    EXPECT_GT(moved, 1.0e-3) << "the step did not move the lattice";
    EXPECT_LT(apart, 1.0e-7 * moved) << "moved " << moved << ", apart " << apart;

    // One Newton iteration, the default: the preconditioned solve takes
    // the torque's antisymmetric term out of the operator, so the two
    // linearizations differ, at the order of the lattice's strain (here
    // 0.01 rad), which is the order of what one iteration leaves anyway.
    std::unique_ptr<Fixture> plainOnce = strained_implicit_lattice("none");
    std::unique_ptr<Fixture> factoredOnce = strained_implicit_lattice("factor");
    plainOnce->assembly->relax(1);
    factoredOnce->assembly->relax(1);
    compare_lattices(*plainOnce, *factoredOnce, start, moved, apart);
    EXPECT_LT(apart, 0.05 * moved) << "moved " << moved << ", apart " << apart;
    double leftByOne = 0.0;
    double unused = 0.0;
    compare_lattices(*plain, *plainOnce, start, unused, leftByOne);
    double leftByOneFactored = 0.0;
    compare_lattices(*plain, *factoredOnce, start, unused, leftByOneFactored);
    EXPECT_LT(leftByOneFactored, 3.0 * leftByOne)
        << "one preconditioned iteration is further from the converged step than one plain iteration: "
        << leftByOneFactored << " against " << leftByOne;
    EXPECT_EQ(factoredOnce->assembly->negativeCurvatureStops, 0);
    EXPECT_EQ(factoredOnce->assembly->solverCeilingHits, 0);
    EXPECT_LT(4 * factoredOnce->assembly->lastSolverIterations, plainOnce->assembly->lastSolverIterations);

    // At the production tolerance.
    std::unique_ptr<Fixture> plainLoose = strained_implicit_lattice("none", 1.0e-4);
    std::unique_ptr<Fixture> factoredLoose = strained_implicit_lattice("factor", 1.0e-4);
    plainLoose->assembly->relax(1);
    factoredLoose->assembly->relax(1);
    EXPECT_GT(plainLoose->assembly->lastSolverIterations, 40);
    EXPECT_LE(factoredLoose->assembly->lastSolverIterations, 6);
    std::cout << "[preconditioner] converged: moved " << moved << ", one iteration leaves " << leftByOne
              << " (plain) and " << leftByOneFactored << " (factor); iterations at 1e-11 "
              << plainOnce->assembly->lastSolverIterations << " and " << factoredOnce->assembly->lastSolverIterations
              << ", at 1e-4 " << plainLoose->assembly->lastSolverIterations << " and "
              << factoredLoose->assembly->lastSolverIterations << std::endl;
}

TEST(ProteinAssembly, TheFactorIsKeptWhileItIsGoodAndRebuiltWhenTheLatticeGrows)
{
    Fixture f("bonded", [](Param &p) {
        p.springConst = 0.0;
        p.gagKsigma = 1000.0;
        p.gagKtheta = 10000.0;
        p.gagKomega = 10000.0;
        p.timeStep = 0.06;
        p.proteinAssemblyMobility = 0.1;
        p.proteinAssemblyRotationalMobility = 0.01;
        p.proteinAssemblyLatticeIntegrator = "implicit";
    });
    ProteinAssembly &assembly = *f.assembly;
    int iteration = 1;
    // One subunit: nothing to precondition.
    assembly.relax(iteration++);
    EXPECT_EQ(assembly.factorBuilds, 0);
    // Every addition changes the matrix and asks for a new factor; the
    // quiet steps between two additions reuse it.
    for (int k = 0; k < 6; k++)
    {
        ASSERT_TRUE(assembly.attempt_addition(iteration));
        const long long before = assembly.factorBuilds;
        assembly.relax(iteration++);
        EXPECT_EQ(assembly.factorBuilds, before + 1) << "after addition " << k;
        for (int quiet = 0; quiet < 4; quiet++)
        {
            assembly.relax(iteration++);
        }
        EXPECT_EQ(assembly.factorBuilds, before + 1) << "quiet steps after addition " << k;
    }
    EXPECT_EQ(assembly.solverCeilingHits, 0);
    EXPECT_LT(assembly.lattice_energy(), 1.0e-3);
}

TEST(ProteinAssembly, AStaleFactorIsRebuiltOnceItHasCostTheRefreshBudget)
{
    // With a budget of zero any solve that takes more iterations than the
    // first one after the build asks for a rebuild; shaking the lattice
    // between steps makes the factor stale.
    Fixture f("bonded", [](Param &p) {
        p.springConst = 0.0;
        p.gagKsigma = 1000.0;
        p.gagKtheta = 10000.0;
        p.gagKomega = 10000.0;
        p.timeStep = 0.06;
        p.proteinAssemblyMobility = 0.1;
        p.proteinAssemblyRotationalMobility = 0.01;
        p.proteinAssemblyLatticeIntegrator = "implicit";
        p.proteinAssemblyImplicitTolerance = 1.0e-9;
        p.proteinAssemblyImplicitRefreshIterations = 0;
    });
    f.grow_all();
    ProteinAssembly &assembly = *f.assembly;
    // A first solve with the factor of the state it starts from sets the
    // count a fresh factor needs.
    perturb_lattice(f, 0.01, 0.01);
    assembly.refresh_bond_forces();
    assembly.relax(1);
    EXPECT_EQ(assembly.factorBuilds, 1);
    const int fresh = assembly.lastSolverIterations;
    ASSERT_GT(fresh, 0);
    bool rebuilt = false;
    for (int step = 0; step < 12 && !rebuilt; step++)
    {
        perturb_lattice(f, 0.02, 0.05);
        assembly.refresh_bond_forces();
        const long long before = assembly.factorBuilds;
        assembly.relax(2 + 2 * step); // with the stale factor, or with one rebuilt inside the solve
        const int stale = assembly.lastSolverIterations;
        const long long between = assembly.factorBuilds;
        assembly.relax(3 + 2 * step); // a step that took more than the fresh count is answered here
        rebuilt = assembly.factorBuilds > before;
        if (between == before && assembly.factorBuilds > before)
        {
            EXPECT_GT(stale, fresh);
        }
    }
    EXPECT_TRUE(rebuilt) << "twelve shakes left the factor as good as new";
    EXPECT_EQ(assembly.solverCeilingHits, 0);
}

TEST(ProteinAssembly, ASolveStoppedAtTheIterationCeilingIsCounted)
{
    std::unique_ptr<Fixture> starved = strained_implicit_lattice("none", 1.0e-11, 5);
    starved->assembly->relax(1);
    EXPECT_EQ(starved->assembly->lastSolverIterations, 5);
    EXPECT_EQ(starved->assembly->solverCeilingHits, 1);
    std::unique_ptr<Fixture> fed = strained_implicit_lattice("none", 1.0e-4, 2000);
    fed->assembly->relax(1);
    EXPECT_EQ(fed->assembly->solverCeilingHits, 0);
}

TEST(ProteinAssembly, TheLatticeEnergyKeyParsesAndIsTheKernelByDefault)
{
    Param param;
    EXPECT_EQ(param.proteinAssemblyLatticeEnergy, "kernel");
    EXPECT_TRUE(import_kv_string("proteinAssemblyLatticeEnergy", "mesh", param));
    EXPECT_EQ(param.proteinAssemblyLatticeEnergy, "mesh");
    EXPECT_THROW(import_kv_string("proteinAssemblyLatticeEnergy", "both", param), std::runtime_error);
    EXPECT_EQ(param.proteinAssemblyLatticeEnergy, "mesh");
}

namespace
{
std::unique_ptr<Fixture> strained_lattice_reporting(const std::string &energySource)
{
    std::unique_ptr<Fixture> f(new Fixture("bonded", [&](Param &p) {
        p.springConst = 0.0;
        p.gagKsigma = 1000.0;
        p.gagKtheta = 10000.0;
        p.gagKomega = 10000.0;
        p.timeStep = 0.06;
        p.proteinAssemblyMobility = 0.1;
        p.proteinAssemblyRotationalMobility = 0.01;
        p.proteinAssemblyLatticeIntegrator = "implicit";
        p.proteinAssemblyLatticeEnergy = energySource;
    }));
    f->grow_all();
    perturb_lattice(*f, 0.05, 0.02);
    return f;
}
} // namespace

TEST(ProteinAssembly, TheLatticeEnergyIsRememberedOnlyForTheSameLattice)
{
    // The remembered energy is compared exactly with a fresh evaluation, and
    // the lattice energy is an OpenMP reduction.
    const slimed_test::OneThread one;
    std::unique_ptr<Fixture> f = strained_lattice_reporting("mesh");
    DynamicMesh &mesh = *f->mesh;
    // The routine itself, which never answers from memory.
    auto direct = [&]() { return mesh.calculate_gag_scaffolding_internal_energy(mesh.param.scaffoldingPoints); };
    auto evaluations = [&]() { return mesh.latticeEnergyMemo.evaluations; };

    long long count = evaluations();
    const double first = mesh.calculate_gag_scaffolding_internal_energy();
    EXPECT_EQ(evaluations(), count + 1);
    EXPECT_GT(first, 1.0);
    EXPECT_EQ(first, direct());
    // Asked again: remembered, and the same number.
    EXPECT_EQ(mesh.calculate_gag_scaffolding_internal_energy(), first);
    EXPECT_EQ(evaluations(), count + 1);

    // Every kind of change is noticed and the energy is the routine's.
    const int monomer = f->assembly->addOrder[3];
    auto changed = [&](const char *what) {
        count = evaluations();
        const double energy = mesh.calculate_gag_scaffolding_internal_energy();
        EXPECT_EQ(evaluations(), count + 1) << what << ": answered from memory";
        EXPECT_EQ(energy, direct()) << what;
        EXPECT_EQ(mesh.calculate_gag_scaffolding_internal_energy(), energy) << what;
        EXPECT_EQ(evaluations(), count + 1) << what << ": not remembered";
        return energy;
    };
    mesh.param.scaffoldingPoints[monomer].set(0, 0, mesh.param.scaffoldingPoints[monomer](0, 0) + 1.0e-9);
    const double moved = changed("a point moved by 1e-9 nm");
    EXPECT_NE(moved, first);
    Matrix axis(3, 1, true);
    axis.set(1, 0, 1.0);
    mesh.gagSubunits[monomer].rotation = test_rotation(axis, 1.0e-9) * mesh.gagSubunits[monomer].rotation;
    const double turned = changed("a subunit turned by 1e-9 rad");
    EXPECT_NE(turned, moved);
    mesh.scaffoldingPointActive[monomer] = 0;
    const double without = changed("a subunit taken out");
    EXPECT_NE(without, turned);
    mesh.scaffoldingPointActive[monomer] = 1;
    EXPECT_EQ(changed("the subunit put back"), turned);
    mesh.param.gagKtheta *= 2.0;
    EXPECT_GT(changed("a stiffness doubled"), turned);
    mesh.param.gagKtheta *= 0.5;
    mesh.gagInteractions[0].expectedSigma += 0.01;
    changed("a rest length changed");
    mesh.gagInteractions[0].expectedSigma -= 0.01;
    mesh.invalidate_gag_scaffolding_internal_energy();
    EXPECT_EQ(changed("the memory dropped"), turned);

    // A dynamics step: the refresh after the lattice has moved computes the
    // energy once, and the full evaluation that follows asks for the same
    // lattice and computes nothing.
    f->assembly->refresh_bond_forces();
    f->assembly->relax(1);
    count = evaluations();
    mesh.Compute_Energy_And_Force();
    EXPECT_EQ(evaluations(), count);
    EXPECT_EQ(mesh.param.energy.energyIdealizedProteinLattice, direct());
    f->assembly->relax(2);
    EXPECT_EQ(evaluations(), count + 1);
    EXPECT_EQ(f->assembly->lattice_energy(), direct());
}

TEST(ProteinAssembly, TheKernelGivesTheMeshItsLatticeEnergyAndTheSameTrajectory)
{
    std::unique_ptr<Fixture> kernel = strained_lattice_reporting("kernel");
    std::unique_ptr<Fixture> own = strained_lattice_reporting("mesh");
    const long long count = kernel->mesh->latticeEnergyMemo.evaluations;
    for (int step = 1; step <= 5; step++)
    {
        for (Fixture *f : {kernel.get(), own.get()})
        {
            if (step == 1)
            {
                f->assembly->refresh_bond_forces();
            }
            f->mesh->Compute_Energy_And_Force();
            f->assembly->relax(step);
        }
        // The energy the run reports is the kernel's, which is the Mesh's
        // own to rounding.
        std::vector<double> generalized(6 * kernel->assembly->monomer_count(), 0.0);
        const double fromKernel = kernel->assembly->lattice_forces_at(kernel->assembly->poses(), generalized);
        const double fromMesh =
            kernel->mesh->calculate_gag_scaffolding_internal_energy(kernel->mesh->param.scaffoldingPoints);
        EXPECT_EQ(kernel->assembly->lattice_energy(), fromKernel) << "step " << step;
        EXPECT_EQ(kernel->mesh->param.energy.energyIdealizedProteinLattice, fromKernel) << "step " << step;
        EXPECT_GT(fromMesh, 0.0);
        EXPECT_NEAR(fromKernel, fromMesh, 1.0e-9 * fromMesh) << "step " << step;
        EXPECT_NEAR(own->mesh->param.energy.energyIdealizedProteinLattice, fromKernel, 1.0e-9 * fromMesh);
    }
    // The Mesh's routine never ran on the kernel's side.
    EXPECT_EQ(kernel->mesh->latticeEnergyMemo.evaluations, count);
    // And the lattice went the same way to the last bit: the energy drives
    // nothing.
    for (int i = 0; i < kernel->assembly->monomer_count(); i++)
    {
        for (int d = 0; d < 3; d++)
        {
            EXPECT_EQ(kernel->assembly->position(i)(d, 0), own->assembly->position(i)(d, 0));
        }
        for (int r = 0; r < 3; r++)
        {
            for (int c = 0; c < 3; c++)
            {
                EXPECT_EQ(kernel->mesh->gagSubunits[i].rotation(r, c), own->mesh->gagSubunits[i].rotation(r, c));
            }
        }
    }
}
