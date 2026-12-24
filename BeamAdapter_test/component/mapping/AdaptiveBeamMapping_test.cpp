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
#include <sofa/testing/BaseTest.h>
#include <sofa/simpleapi/SimpleApi.h>

#include <sofa/simulation/common/SceneLoaderXML.h>
#include <sofa/simulation/Node.h>
#include <sofa/simulation/Simulation.h>

#include <BeamAdapter/component/mapping/AdaptiveBeamMapping.h>
#include <sofa/component/statecontainer/MechanicalObject.h>

namespace beamadapter_test
{
using namespace sofa::testing;
using namespace sofa::defaulttype;
using namespace sofa::core::objectmodel;
using namespace beamadapter;

class AdaptiveBeamMapping_test : public BaseTest
{
public:
    using Mapping = AdaptiveBeamMapping<Rigid3Types, Vec3Types>;
    using MechanicalObject = sofa::component::statecontainer::MechanicalObject<Vec3Types>;

    void doSetUp() override
    {
        sofa::simpleapi::importPlugin("BeamAdapter");
        sofa::simpleapi::importPlugin(Sofa.Component.StateContainer);
        sofa::simpleapi::importPlugin(Sofa.Component.Topology.Container.Constant);
    }

    void doTearDown() override
    {
        if (m_root != nullptr)
            sofa::simulation::node::unload(m_root);
    }

    void loadScene(const std::string& scene)
    {
        m_root = sofa::simulation::SceneLoaderXML::loadFromMemory("testscene", scene.c_str());
        ASSERT_NE(m_root.get(), nullptr);
        sofa::simulation::node::initRoot(m_root.get());
    }

    /// The mapping spreads its points over the beams of a mesh: three beams of length 1, 2 and 3
    void testPointsPerBeam();

private:
    sofa::simulation::Node::SPtr m_root = nullptr;
};


void AdaptiveBeamMapping_test::testPointsPerBeam()
{
    const std::string scene =
        "<?xml version='1.0'?>"
        "<Node name='Root' gravity='0 0 0' dt='0.01'>                                                                   "
        "   <MeshTopology name='mesh' edges='0 1  1 2  2 3'/>                                                           "
        "   <MechanicalObject name='frames' template='Rigid3d' position='0 0 0 0 0 0 1  1 0 0 0 0 0 1                   "
        "                                                                3 0 0 0 0 0 1  6 0 0 0 0 0 1'/>                "
        "   <BeamInterpolation name='interpolation' radius='0.1'/>                                                      "
        "   <Node name='Mapped'>                                                                                        "
        "       <MechanicalObject name='points' template='Vec3d' position='0 0 0'/>                                     "
        "       <AdaptiveBeamMapping name='mapping' interpolation='@../interpolation' input='@../frames' output='@points'"
        "           nbPointsPerBeam='2'/>                                                                               "
        "   </Node>                                                                                                     "
        "</Node>                                                                                                        ";

    loadScene(scene);

    const Mapping* mapping = m_root->get<Mapping>(BaseContext::SearchDown);
    ASSERT_NE(mapping, nullptr);
    const MechanicalObject* points = m_root->get<MechanicalObject>(BaseContext::SearchDown);
    ASSERT_NE(points, nullptr);

    // both extremities and the middle of each beam
    const std::vector<SReal> expected { 0, 0.5, 1, 2, 3, 4.5, 6 };

    const auto& curvAbs = mapping->d_segmentsCurvAbs.getValue();
    ASSERT_EQ(curvAbs.size(), expected.size());
    const auto positions = points->readPositions();
    ASSERT_EQ(positions.size(), expected.size());

    for (std::size_t i = 0; i < expected.size(); ++i)
    {
        EXPECT_NEAR(curvAbs[i], expected[i], 1e-10) << "point " << i;
        EXPECT_NEAR(positions[i][0], expected[i], 1e-10) << "point " << i;
    }
}


TEST_F(AdaptiveBeamMapping_test, testPointsPerBeam)
{
    testPointsPerBeam();
}

} // namespace beamadapter_test
