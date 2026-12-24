/******************************************************************************
*                              BeamAdapter plugin                             *
*                  (c) 2006 Inria, University of Lille, CNRS                  *
*                                                                             *
* This program is free software; you can redistribute it and/or modify it     *
* under the terms of the GNU Lesser General Public License as published by    *
* the Free Software Foundation; either version 2.1 of the License, or (at     *
* your option) any later version.                                             *
*                                                                             *
* This program is distributed in the hope that it will be useful, but WITHOUT *
* ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or       *
* FITNESS FOR A PARTICULAR PURPOSE. See the GNU Lesser General Public License *
* for more details.                                                           *
*                                                                             *
* You should have received a copy of the GNU Lesser General Public License    *
* along with this program. If not, see <http://www.gnu.org/licenses/>.        *
*******************************************************************************
* Authors: see Authors.md                                                     *
*                                                                             *
* Contact information: contact@sofa-framework.org                             *
******************************************************************************/
#include <sofa/testing/BaseSimulationTest.h>
#include <sofa/helper/BackTrace.h>
#include <sofa/component/statecontainer/MechanicalObject.h>

#include <string>
using std::string;

using sofa::core::topology::BaseMeshTopology ;
using sofa::core::objectmodel::Data ;

using sofa::helper::WriteAccessor ;
using sofa::defaulttype::Rigid3Types ;

#include <sofa/simulation/common/SceneLoaderXML.h>
using sofa::simulation::SceneLoaderXML ;

#include <sofa/simulation/Simulation.h>
using sofa::simulation::Simulation;
using sofa::simulation::Simulation ;
using sofa::simulation::Node ;
using sofa::core::objectmodel::New ;
using sofa::core::objectmodel::BaseData ;
using sofa::component::statecontainer::MechanicalObject ;

#include <sofa/simpleapi/SimpleApi.h>

#include <BeamAdapter/component/constraint/AdaptiveBeamSlidingConstraint.h>
#include <BeamAdapter/component/constraint/ProjectionSearch.h>
#include <BeamAdapter/component/BeamInterpolation.h>
#include <BeamAdapter/component/WireBeamInterpolation.h>
#include <BeamAdapter/component/controller/InterventionalRadiologyController.h>

#include <algorithm>
#include <cmath>
#include <sstream>
#include <vector>

using namespace beamadapter;

namespace beamadapter_test
{

template <typename DataTypes>
struct AdaptiveBeamSlidingConstraintTest : public sofa::testing::BaseSimulationTest, AdaptiveBeamSlidingConstraint<DataTypes>
{
    void normalBehavior(){
        simulation::Simulation* simu = sofa::simulation::MainSimulation::getSimulation();
        assert(simu);

        typename AdaptiveBeamSlidingConstraint<DataTypes>::SPtr thisObject = New<AdaptiveBeamSlidingConstraint<DataTypes>>();
        thisObject->setName("myname");
        EXPECT_TRUE(thisObject->getName() == "myname");
        EXPECT_TRUE(thisObject->findLink("interpolation") != nullptr );

        Node::SPtr node = simu->createNewGraph("root");
        typename MechanicalObject<DataTypes>::SPtr mecaobject = New<MechanicalObject<DataTypes> >();
        typename WireBeamInterpolation<DataTypes>::SPtr interpolation = New<WireBeamInterpolation<DataTypes> >();

        interpolation->findData("name")->read("wireInterpolation");
        node->addObject(mecaobject);
        node->addObject(interpolation);
        node->addObject(thisObject);
        thisObject->findLink("interpolation")->read("@./wireInterpolation");

        EXPECT_NO_THROW( thisObject->init() );
        EXPECT_NO_THROW( thisObject->reset() );
    }

};

using ::testing::Types;
typedef Types<Rigid3Types> DataTypes;

TYPED_TEST_SUITE(AdaptiveBeamSlidingConstraintTest, DataTypes);

TYPED_TEST(AdaptiveBeamSlidingConstraintTest, NormalBehavior) {
    this->normalBehavior() ;
}


/// Points that slide along beams
class SlidingOnBeam_test : public sofa::testing::BaseTest
{
public:
    void doSetUp() override
    {
        sofa::simpleapi::importPlugin("BeamAdapter");
        sofa::simpleapi::importPlugin(Sofa.Component.AnimationLoop);
        sofa::simpleapi::importPlugin(Sofa.Component.Constraint.Lagrangian.Correction);
        sofa::simpleapi::importPlugin(Sofa.Component.Constraint.Lagrangian.Solver);
        sofa::simpleapi::importPlugin(Sofa.Component.Constraint.Projective);
        sofa::simpleapi::importPlugin(Sofa.Component.IntegrationScheme.Backward);
        sofa::simpleapi::importPlugin(Sofa.Component.LinearSolver.Direct);
        sofa::simpleapi::importPlugin(Sofa.Component.LinearSolver.Iterative);
        sofa::simpleapi::importPlugin(Sofa.Component.Mass);
        sofa::simpleapi::importPlugin(Sofa.Component.SolidMechanics.Spring);
        sofa::simpleapi::importPlugin(Sofa.Component.StateContainer);
        sofa::simpleapi::importPlugin(Sofa.Component.Topology.Container.Constant);
        sofa::simpleapi::importPlugin(Sofa.Component.Topology.Container.Dynamic);
        sofa::simpleapi::importPlugin(Sofa.Component.Topology.Container.Grid);
    }

    void doTearDown() override
    {
        if (m_root != nullptr)
            sofa::simulation::node::unload(m_root);
    }

    void loadScene(const std::string& scene, int nbSteps = 0)
    {
        m_root = SceneLoaderXML::loadFromMemory("testscene", scene.c_str());
        ASSERT_NE(m_root.get(), nullptr);
        sofa::simulation::node::initRoot(m_root.get());
        for (int i = 0; i < nbSteps; ++i)
            sofa::simulation::node::animate(m_root.get());
    }

    /// Scene with constraints
    static std::string scene(const std::string& gravity, const std::string& dt, const std::string& content)
    {
        return
            "<Node name='Root' gravity='" + gravity + "' dt='" + dt + "'>                                                     "
            "   <FreeMotionAnimationLoop/>                                                                                    "
            "   <BlockGaussSeidelConstraintSolver name='solver' tolerance='1e-10' maxIterations='1000'/>                      "
            + content +
            "</Node>                                                                                                          ";
    }

    /// Instruments of length 100, straight along x when nothing bends them. Their controller moves the first one out of the origin, at the
    /// given speed
    static std::string deployingWire(const std::string& name, const std::string& speed, const std::string& youngModulus = "20000",
                                     const std::vector<std::string>& interpolations = {"interpolation"})
    {
        std::string instruments, names, tips;
        for (const std::string& interpolation : interpolations)
        {
            instruments += "<WireBeamInterpolation name='" + interpolation + "' WireRestShape='@../" + name + "Shape/RestShape'/>"
                           "<AdaptiveBeamForceFieldAndMass interpolation='@" + interpolation + "'/>";
            names += interpolation + " ";
            tips += "0 ";
        }
        return
            "<Node name='" + name + "Shape'>                                                                                  "
            "   <RodStraightSection name='Section' youngModulus='" + youngModulus + "' radius='0.9' massDensity='0.00000155'  "
            "       length='100' nbBeams='20' nbEdgesCollis='20' nbEdgesVisu='20'/>                                           "
            "   <WireRestShape name='RestShape' template='Rigid3d' wireMaterials='@Section'/>                                 "
            "   <EdgeSetTopologyContainer/> <EdgeSetTopologyModifier/>                                                        "
            "</Node>                                                                                                          "
            "<Node name='" + name + "'>                                                                                       "
            "   <EulerImplicitIntegrationScheme rayleighStiffness='0' rayleighMass='0'/> <BTDLinearSolver/>                   "
            "   <RegularGridTopology n='40 1 1' min='0 0 0' max='0 0 0'/>                                                     "
            "   <MechanicalObject name='frames' template='Rigid3d'/>                                                          "
            + instruments +
            "   <InterventionalRadiologyController name='controller' template='Rigid3d' instruments='" + names + "'           "
            "       startingPos='0 0 0 0 0 0 1' xtip='" + tips + "' speed='" + speed + "'/>                                   "
            "   <FixedProjectiveConstraint indices='0'/>                                                                      "
            "   <RestShapeSpringsForceField points='@controller.indexFirstNode' angularStiffness='1e8' stiffness='1e8'/>      "
            "   <LinearSolverConstraintCorrection wire_optimization='true'/>                                                  "
            "</Node>                                                                                                          ";
    }

    /// Beams from a mesh, between frames that follow one another
    static std::string meshBeams(const std::vector<Rigid3Types::Coord>& frames, const std::string& youngModulus, const std::string& fixedFrames)
    {
        std::ostringstream positions, edges;
        positions.precision(17);
        for (std::size_t i = 0; i < frames.size(); ++i)
        {
            positions << frames[i] << "  ";
            if (i > 0)
                edges << i - 1 << " " << i << "  ";
        }
        return
            "<Node name='Beams'>                                                                                              "
            "   <EulerImplicitIntegrationScheme rayleighStiffness='0' rayleighMass='0'/> <BTDLinearSolver/>                   "
            "   <MeshTopology edges='" + edges.str() + "'/>                                                                   "
            "   <MechanicalObject name='frames' template='Rigid3d' position='" + positions.str() + "'/>                       "
            "   <BeamInterpolation name='interpolation' radius='0.01' defaultYoungModulus='" + youngModulus + "'/>            "
            "   <AdaptiveBeamForceFieldAndMass interpolation='@interpolation' massDensity='100'/>                             "
            "   <FixedProjectiveConstraint " + fixedFrames + "/>                                                              "
            "   <LinearSolverConstraintCorrection/>                                                                           "
            "</Node>                                                                                                          ";
    }

    /// Point of a vertical circle around the origin, at an angle in degrees from its lowest point
    static sofa::type::Vec3 pointOnCircle(SReal angle, SReal radius = 1)
    {
        const SReal a = angle * M_PI / 180;
        return { radius * std::sin(a), -radius * std::cos(a), 0 };
    }

    /// Fixed beams of 10 degrees along this circle, from -70 to 70 degrees
    static std::string fixedArc()
    {
        std::vector<Rigid3Types::Coord> frames;
        for (int angle = -70; angle <= 70; angle += 10)
            frames.emplace_back(pointOnCircle(angle), sofa::type::Quat<SReal>(sofa::type::Vec3(0, 0, 1), angle * M_PI / 180));
        return meshBeams(frames, "1e8", "fixAll='true'");
    }

    /// Points of 0.1 kg, without friction
    static std::string freePoints(const std::vector<sofa::type::Vec3>& points, const std::string& otherComponents = "")
    {
        std::ostringstream positions;
        positions.precision(17);
        for (const auto& point : points)
            positions << point << " 0 0 0 1  ";
        return
            "<Node name='Points'>                                                                                             "
            "   <EulerImplicitIntegrationScheme rayleighStiffness='0' rayleighMass='0'/>                                      "
            "   <CGLinearSolver iterations='10' tolerance='1e-15' threshold='1e-15'/>                                         "
            "   <MechanicalObject name='points' template='Rigid3d' position='" + positions.str() + "'/>                       "
            "   <UniformMass vertexMass='0.1 1 [1 0 0,0 1 0,0 0 1]'/>                                                         "
            "   <UncoupledConstraintCorrection/>                                                                              "
            + otherComponents +
            "</Node>                                                                                                          ";
    }

    static std::string slidingConstraint(const std::string& beams, const std::string& points, const std::string& attributes)
    {
        return "<AdaptiveBeamSlidingConstraint name='constraint' template='Rigid3d' object1='" + beams + "' object2='" + points + "' " + attributes + "/>";
    }

    const MechanicalObject<Rigid3Types>* getState(const std::string& node) const
    {
        return m_root->getChild(node)->get<MechanicalObject<Rigid3Types> >();
    }

    /// Height of a point after a free fall, integrated as in the scenes
    static SReal freeFall(SReal gravity, SReal dt, int nbSteps)
    {
        return gravity * dt * dt * nbSteps * (nbSteps + 1) / 2;
    }

    /// The abscissas of an instrument count from its base, also when it is only partly out
    void testSearchOnDeployingWire();

    /// The projection is found from any starting point, for points on both sides of the beams
    void testSearchOnArc();

    /// The nodes of an instrument that slides inside another one stay on it, while both come out and bend
    void testWireInWire();

    /// The points are constrained as long as the instrument passes through them: once it reaches them, and until it is pulled back
    void testPointsReachedByWire();

    /// Points along the arc are pendulums: they stay on it, and go from one side to the other, through many beams and up to the last one
    void testPendulums();

    /// A point beyond an extremity and a disabled one fall
    void testUnconstrainedPoints();

    /// The beam bends under a point, unless the constraint is one-way
    void testOneWay();

    /// Nothing can move when the constraint of a fixed point is one-way: there is no compliance
    void testOneWayOnFixedPoint();

    /// With a coarse projection, a point is held on a tangent of the beam, next to it
    void testProjectionTolerance();

    /// Without an interpolation, there is an error message but no constraint
    void testMissingInterpolation();

protected:
    Node::SPtr m_root = nullptr;
};


void SlidingOnBeam_test::testSearchOnDeployingWire()
{
    loadScene(scene("0 0 0", "0.01", deployingWire("Wire", "40")), 100);

    auto* interpolation = m_root->get<WireBeamInterpolation<Rigid3Types> >(sofa::core::objectmodel::BaseContext::SearchDown);
    ASSERT_NE(interpolation, nullptr);
    const auto positions = interpolation->getMState()->readPositions();

    SReal deployedLength = 0;
    for (sofa::Index i = 0; i < interpolation->getNumBeams(); ++i)
        deployedLength += interpolation->getLength(i);
    ASSERT_NEAR(deployedLength, 40, 1e-6); // of 100, straight along x

    for (const SReal x : {3.2, 20.3, 38.9})
    {
        SReal abscissa = -1;
        for (const std::string step : {"unknown abscissa", "abscissa of the previous step"})
        {
            ProjectionSearch<Rigid3Types> search(interpolation, {x, 0.5, 0}, positions.ref(), abscissa, 1e-5);
            EXPECT_TRUE(search.doSearch(abscissa)) << "x " << x << ", " << step;
            EXPECT_NEAR(abscissa, 60 + x, 1e-4) << "x " << x << ", " << step;
        }
    }
}


void SlidingOnBeam_test::testSearchOnArc()
{
    loadScene(scene("0 0 0", "0.005", fixedArc()));

    auto* interpolation = m_root->get<BeamInterpolation<Rigid3Types> >(sofa::core::objectmodel::BaseContext::SearchDown);
    ASSERT_NE(interpolation, nullptr);
    const auto positions = interpolation->getMState()->readPositions();
    const SReal length = interpolation->getRestTotalLength();
    ASSERT_NEAR(length, 140 * M_PI / 180, 1e-4);

    const auto project = [&](SReal angle, SReal radius, SReal& abscissa)
    {
        ProjectionSearch<Rigid3Types> search(interpolation, pointOnCircle(angle, radius), positions.ref(), abscissa, 1e-6);
        return search.doSearch(abscissa);
    };

    for (const SReal angle : {-69.5, -60.0, -33.3, 0.0, 12.0, 61.0, 69.9})
        for (const SReal radius : {0.95, 1.0, 1.05})
            for (const SReal start : {-1.0, 0.0, 0.5 * length, length})
            {
                SReal abscissa = start;
                EXPECT_TRUE(project(angle, radius, abscissa)) << angle << " degrees, radius " << radius << ", from " << start;
                EXPECT_NEAR(abscissa / length, (angle + 70) / 140, 1e-4) << angle << " degrees, radius " << radius << ", from " << start;
            }

    for (const SReal angle : {-75.0, 80.0}) // beyond the extremities
        for (const SReal start : {0.0, length})
        {
            SReal abscissa = start;
            EXPECT_FALSE(project(angle, 1, abscissa)) << angle << " degrees, from " << start;
        }
}


void SlidingOnBeam_test::testWireInWire()
{
    loadScene(scene("0 -9810 0", "0.01",
        deployingWire("Catheter", "40", "20000") + deployingWire("Guidewire", "30", "20") +
        slidingConstraint("@Catheter/frames", "@Guidewire/frames", "interpolation='@Catheter/interpolation'")));

    for (int step = 1; step <= 150; ++step)
    {
        sofa::simulation::node::animate(m_root.get());

        const auto catheter = getState("Catheter")->readPositions();
        const auto guidewire = getState("Guidewire")->readPositions();
        for (std::size_t i = 0; i < guidewire.size(); ++i)
        {
            const auto& point = guidewire[i].getCenter();
            SReal distance = (point - catheter[0].getCenter()).norm();
            for (std::size_t j = 1; j < catheter.size(); ++j) // the beams, as segments
            {
                const auto start = catheter[j - 1].getCenter(), beam = catheter[j].getCenter() - start;
                const SReal ratio = beam.norm2() > 0 ? std::clamp((point - start) * beam / beam.norm2(), 0_sreal, 1_sreal) : 0_sreal;
                distance = std::min(distance, (start + beam * ratio - point).norm());
            }
            ASSERT_LT(distance, 0.1) << "node " << i << ", step " << step;
        }
    }

    EXPECT_LT(getState("Catheter")->readPositions()->back().getCenter()[1], -5);
}


void SlidingOnBeam_test::testPointsReachedByWire()
{
    // the points slide along the second instrument of the controller, which comes out after the first one
    loadScene(scene("0 0 0", "0.01", deployingWire("Wires", "40", "20000", {"first", "second"}) + freePoints({{5, 0, 0}, {15, 0, 0}, {25, 0, 0}}) +
        slidingConstraint("@Wires/frames", "@Points/points", "interpolation='@Wires/second'")));

    auto* controller = m_root->get<InterventionalRadiologyController<Rigid3Types> >(sofa::core::objectmodel::BaseContext::SearchDown);
    ASSERT_NE(controller, nullptr);

    const auto nbConstrainedPoints = [&](double speed, int nbSteps)
    {
        controller->d_speed.setValue(speed);
        for (int i = 0; i < nbSteps; ++i)
            sofa::simulation::node::animate(m_root.get());
        return std::stoi(m_root->getObject("solver")->findData("currentNumConstraints")->getValueString()) / 3.;
    };

    EXPECT_EQ(nbConstrainedPoints(40, 50), 0); // only the first instrument is out
    controller->d_controlledInstrument.setValue(1);
    EXPECT_EQ(nbConstrainedPoints(40, 10), 0); // the tip of the second one is at 4
    EXPECT_EQ(nbConstrainedPoints(40, 20), 1); // at 12
    EXPECT_EQ(nbConstrainedPoints(40, 40), 3); // at 28
    EXPECT_EQ(nbConstrainedPoints(-40, 20), 2); // back at 20
    EXPECT_EQ(nbConstrainedPoints(40, 20), 3);
}


void SlidingOnBeam_test::testPendulums()
{
    const std::vector<SReal> startAngles { -65, -20, 40 };
    std::vector<sofa::type::Vec3> starts;
    for (const SReal angle : startAngles)
        starts.push_back(pointOnCircle(angle));
    loadScene(scene("0 -9.81 0", "0.005", fixedArc() + freePoints(starts) +
        slidingConstraint("@Beams/frames", "@Points/points", "interpolation='@Beams/interpolation'")));

    std::vector<SReal> otherSide(starts.size(), 0); // largest angle reached on the other side
    for (int step = 1; step <= 220; ++step)         // half a period of the first one
    {
        sofa::simulation::node::animate(m_root.get());

        const auto positions = getState("Points")->readPositions();
        for (std::size_t i = 0; i < starts.size(); ++i)
        {
            const auto& point = positions[i].getCenter();
            const SReal angle = std::atan2(point[0], -point[1]) * 180 / M_PI;
            ASSERT_NEAR(point.norm(), 1, 1e-3) << "point " << i << " at " << angle << " degrees, step " << step;
            ASSERT_LT(std::abs(angle), std::abs(startAngles[i]) + 0.1) << "point " << i << ", step " << step;
            if (angle * startAngles[i] < 0)
                otherSide[i] = std::max(otherSide[i], std::abs(angle));
        }
    }

    for (std::size_t i = 0; i < starts.size(); ++i)
        EXPECT_GT(otherSide[i], 0.95 * std::abs(startAngles[i])) << "point " << i;
    EXPECT_GT(otherSide[0], 60); // in the last beam
}


void SlidingOnBeam_test::testUnconstrainedPoints()
{
    const sofa::type::Vec3 fall(0, freeFall(-9.81, 0.005, 20), 0);
    loadScene(scene("0 -9.81 0", "0.005", fixedArc() + freePoints({pointOnCircle(0), pointOnCircle(80), pointOnCircle(0)}) +
        slidingConstraint("@Beams/frames", "@Points/points", "interpolation='@Beams/interpolation' disabledDOFs='2'")), 20);

    const auto positions = getState("Points")->readPositions();
    EXPECT_LT((positions[0].getCenter() - pointOnCircle(0)).norm(), 1e-6);
    EXPECT_LT((positions[1].getCenter() - pointOnCircle(80) - fall).norm(), 1e-6);
    EXPECT_LT((positions[2].getCenter() - pointOnCircle(0) - fall).norm(), 1e-6);
}


void SlidingOnBeam_test::testOneWay()
{
    std::vector<Rigid3Types::Coord> frames;
    for (int x = 0; x <= 4; ++x)
        frames.emplace_back(sofa::type::Vec3(x, 0, 0), sofa::type::Quat<SReal>::identity());

    SReal middle[2];
    for (const bool oneWay : {false, true})
    {
        loadScene(scene("0 -9.81 0", "0.005", meshBeams(frames, "1e10", "indices='0 4'") + freePoints({{2, 0, 0}}) +
            slidingConstraint("@Beams/frames", "@Points/points", "interpolation='@Beams/interpolation' oneWay='" + std::to_string(oneWay) + "'")), 100);

        middle[oneWay] = getState("Beams")->readPositions()[2].getCenter()[1];
        EXPECT_NEAR(getState("Points")->readPositions()[0].getCenter()[1], middle[oneWay], 1e-3) << "the point is not on the beam, one-way: " << oneWay;
    }
    EXPECT_LT(middle[1], 0); // sags under its own weight
    EXPECT_LT(middle[0], 2 * middle[1]);
}


void SlidingOnBeam_test::testOneWayOnFixedPoint()
{
    loadScene(scene("0 -9.81 0", "0.005", fixedArc() + freePoints({pointOnCircle(20), pointOnCircle(0)}, "<FixedProjectiveConstraint indices='0'/>") +
        slidingConstraint("@Beams/frames", "@Points/points", "interpolation='@Beams/interpolation' oneWay='1'")), 20);

    const auto positions = getState("Points")->readPositions();
    EXPECT_LT((positions[0].getCenter() - pointOnCircle(20)).norm(), 1e-6);
    EXPECT_LT((positions[1].getCenter() - pointOnCircle(0)).norm(), 1e-6);
}


void SlidingOnBeam_test::testProjectionTolerance()
{
    const auto distanceToBeam = [&](const std::string& tolerance)
    {
        loadScene(scene("0 0 0", "0.005", fixedArc() + freePoints({pointOnCircle(3.5)}) +
            slidingConstraint("@Beams/frames", "@Points/points", "interpolation='@Beams/interpolation' projectionTolerance='" + tolerance + "'")), 1);
        return std::abs(getState("Points")->readPositions()[0].getCenter().norm() - 1);
    };

    EXPECT_LT(distanceToBeam("1e-5"), 5e-6);
    EXPECT_GT(distanceToBeam("0.1"), 1e-5);
}


void SlidingOnBeam_test::testMissingInterpolation()
{
    EXPECT_MSG_EMIT(Error);
    const std::string frames = "<Node name='Beams'> <MechanicalObject name='frames' template='Rigid3d' position='0 0 0 0 0 0 1  10 0 0 0 0 0 1'/> </Node>";
    loadScene(scene("0 -9810 0", "0.01", frames + freePoints({{5, 0, 0}}) + slidingConstraint("@Beams/frames", "@Points/points", "")), 20);

    EXPECT_NEAR(getState("Points")->readPositions()[0].getCenter()[1], freeFall(-9810, 0.01, 20), 1e-6);
}


TEST_F(SlidingOnBeam_test, searchOnDeployingWire)
{
    testSearchOnDeployingWire();
}

TEST_F(SlidingOnBeam_test, searchOnArc)
{
    testSearchOnArc();
}

TEST_F(SlidingOnBeam_test, wireInWire)
{
    testWireInWire();
}

TEST_F(SlidingOnBeam_test, pointsReachedByWire)
{
    testPointsReachedByWire();
}

TEST_F(SlidingOnBeam_test, pendulums)
{
    testPendulums();
}

TEST_F(SlidingOnBeam_test, unconstrainedPoints)
{
    testUnconstrainedPoints();
}

TEST_F(SlidingOnBeam_test, oneWay)
{
    testOneWay();
}

TEST_F(SlidingOnBeam_test, oneWayOnFixedPoint)
{
    testOneWayOnFixedPoint();
}

TEST_F(SlidingOnBeam_test, projectionTolerance)
{
    testProjectionTolerance();
}

TEST_F(SlidingOnBeam_test, missingInterpolation)
{
    testMissingInterpolation();
}

}
