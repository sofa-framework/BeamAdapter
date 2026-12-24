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
#include <BeamAdapter/component/WireBeamInterpolation.h>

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


/// Points along beams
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
        sofa::simpleapi::importPlugin(Sofa.Component.SolidMechanics.Spring);
        sofa::simpleapi::importPlugin(Sofa.Component.StateContainer);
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

    /// Instrument of length 100, straight along x when nothing bends it. It comes out of the origin at the given speed
    static std::string deployingWire(const std::string& name, const std::string& speed, const std::string& youngModulus = "20000")
    {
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
            "   <WireBeamInterpolation name='interpolation' WireRestShape='@../" + name + "Shape/RestShape'/>                 "
            "   <AdaptiveBeamForceFieldAndMass interpolation='@interpolation'/>                                               "
            "   <InterventionalRadiologyController name='controller' template='Rigid3d' instruments='interpolation'           "
            "       startingPos='0 0 0 0 0 0 1' xtip='0' speed='" + speed + "'/>                                              "
            "   <FixedProjectiveConstraint indices='0'/>                                                                      "
            "   <RestShapeSpringsForceField points='@controller.indexFirstNode' angularStiffness='1e8' stiffness='1e8'/>      "
            "   <LinearSolverConstraintCorrection wire_optimization='true'/>                                                  "
            "</Node>                                                                                                          ";
    }

    /// The abscissas of an instrument count from its base, also when it is only partly out
    void testSearchOnDeployingWire();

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


TEST_F(SlidingOnBeam_test, searchOnDeployingWire)
{
    testSearchOnDeployingWire();
}

}
