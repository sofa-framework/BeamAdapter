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
#pragma once

//////////////////////// Inclusion of headers...from wider to narrower/closer //////////////////////
#include <sofa/core/visual/VisualParams.h>

#include <BeamAdapter/component/constraint/AdaptiveBeamSlidingConstraint.h>
#include <sofa/core/behavior/ConstraintResolution.h>

#include <algorithm>


namespace beamadapter
{

using sofa::core::behavior::ConstraintResolution ;
using sofa::core::ConstraintParams;
using sofa::helper::ReadAccessor;

/*!
 * \class AdaptiveBeamSlidingConstraintResolution
 * @brief AdaptiveBeamSlidingConstraintResolution Class
 */
class AdaptiveBeamSlidingConstraintResolution : public ConstraintResolution
{
public:
    AdaptiveBeamSlidingConstraintResolution(double* sliding = nullptr);

    virtual void init(int line, double** w, double* force);
    virtual void resolution(int line, double** w, double* d, double* force);
    virtual void store(int line, double* force, bool convergence);

    void resolution(int line, double** w, double* d, double* force, double* dfree);

protected:
    double* m_slidingDisp;
    double  m_slidingW;
};


template<class DataTypes>
AdaptiveBeamSlidingConstraint<DataTypes>::AdaptiveBeamSlidingConstraint(TypedMechanicalState* object1, TypedMechanicalState* object2)
    : Inherit(object1, object2)
    , m_interpolation(initLink("interpolation", "link to the interpolation of the beam (object1)"))
    , d_projectionTolerance(initData(&d_projectionTolerance, 1e-5_sreal, "projectionTolerance", "Precision of the projection of the points on the beam: a length along the beam, in the unit of the scene"))
    , d_oneWay(initData(&d_oneWay, false, "oneWay", "If true, only the points (object2) are constrained: the beam (object1) does not feel them"))
    , d_disabledDOFs(initData(&d_disabledDOFs, "disabledDOFs", "Indices of the points that are not constrained"))
{
}

template<class DataTypes>
AdaptiveBeamSlidingConstraint<DataTypes>::AdaptiveBeamSlidingConstraint(TypedMechanicalState* object)
    : AdaptiveBeamSlidingConstraint(object, object)
{
}

template<class DataTypes>
AdaptiveBeamSlidingConstraint<DataTypes>::AdaptiveBeamSlidingConstraint()
    : AdaptiveBeamSlidingConstraint(nullptr, nullptr)
{
}

template<class DataTypes>
void AdaptiveBeamSlidingConstraint<DataTypes>::init()
{
    PairInteractionConstraint<DataTypes>::init();

    if(mstate1 == nullptr || mstate2 == nullptr)
        msg_error() << "This component needs to be linked to two MechanicalObject.";

    if(!m_interpolation.get())
        msg_error() << "This component needs to be linked to the interpolation of a beam.";

    this->d_componentState.setValue(sofa::core::objectmodel::ComponentState::Loading);
}

template<class DataTypes>
void AdaptiveBeamSlidingConstraint<DataTypes>::reset()
{
    this->d_componentState.setValue(sofa::core::objectmodel::ComponentState::Loading);
}

template<class DataTypes>
bool AdaptiveBeamSlidingConstraint<DataTypes>::isReady()
{
    const auto* interpolation = m_interpolation.get();
    if (!interpolation || !interpolation->isComponentStateValid() || interpolation->getNumBeams() == 0)
        return false;

    if (this->d_componentState.getValue() == sofa::core::objectmodel::ComponentState::Loading)
    {
        internalInit();
        this->d_componentState.setValue(sofa::core::objectmodel::ComponentState::Valid);
    }

    return true;
}

template<class DataTypes>
void AdaptiveBeamSlidingConstraint<DataTypes>::internalInit()
{
    // We search for the closest segment, on which to project each point
    // Convention : object1 is the beam model, object2 is the list of point constraints

    ReadAccessor<Data<VecCoord> > x1 = mstate1->read(sofa::core::vec_id::read_access::position) ;
    ReadAccessor<Data<VecCoord> > x2 = mstate2->read(sofa::core::vec_id::read_access::position) ;

    unsigned int m2Size = x2.size();
    m_previousPositions.clear();
    m_previousPositions.resize(m2Size);
    m_projected.clear();
    m_projected.resize(m2Size);
    m_displacements.clear();
    m_displacements.resize(m2Size);

    BaseBeamInterpolation<DataTypes>* interpolation = m_interpolation.get();

    for(unsigned int i=0; i<m2Size; i++)
    {
        Real r = -1;
        bool p = false;
        if (!interpolation->isControlled()) // the abscissas of an instrument do not count from its first beam
            p = interpolation->getApproximateCurvAbs(x2[i].getCenter(), x1.ref(), r);

        m_previousPositions[i] = r;
        m_projected[i] = p;
    }
}


template<class DataTypes>
bool AdaptiveBeamSlidingConstraint<DataTypes>::getCurvAbsOfProjection(const Vec3& x_input, const VecCoord& vecX, Real& xcurv_output, const Real& tolerance)
{
    BaseBeamInterpolation<DataTypes>* interpolation = m_interpolation.get();

    // We have put all the code in a new class, because it uses a lot of custom functions and data
    ProjectionSearch<DataTypes> ps(interpolation, x_input, vecX, xcurv_output, tolerance);
    return ps.doSearch(xcurv_output);
}


template<class DataTypes>
void AdaptiveBeamSlidingConstraint<DataTypes>::buildConstraintMatrix(const ConstraintParams * cParams,
                                                              DataMatrixDeriv &c1_d, DataMatrixDeriv &c2_d,
                                                              unsigned int &constraintId,
                                                              const DataVecCoord &x1_d, const DataVecCoord &x2_d)
{
    SOFA_UNUSED(cParams);

    if (!isReady())
        return;

    m_violations.clear();
    m_nbConstraints = 0;
    m_cid = constraintId;

    Transform Tnode0, Tnode1, Tresult;
    Real baryCoord;
    unsigned int beam = 0;

    ReadAccessor<Data<VecCoord> > x1free=mstate1->read(sofa::core::vec_id::read_access::freePosition) ;
    ReadAccessor<Data<VecCoord> > x2free=mstate2->read(sofa::core::vec_id::read_access::freePosition) ;

    unsigned int m2 = x2free.size();
    BaseBeamInterpolation<DataTypes>* interpolation = m_interpolation.get();
    auto c1 = sofa::helper::getWriteOnlyAccessor(c1_d);
    auto c2 = sofa::helper::getWriteOnlyAccessor(c2_d);
    const VecCoord& x1= x1_d.getValue();
    const VecCoord& x2= x2_d.getValue();

    const SReal projectionTolerance = d_projectionTolerance.getValue();
    const bool oneWay = d_oneWay.getValue();
    const auto& disabledDOFs = d_disabledDOFs.getValue();

    for(unsigned int i=0; i<m2 ; i++)
    {
        m_projected[i] = false;
        if (std::find(disabledDOFs.begin(), disabledDOFs.end(), i) != disabledDOFs.end())
            continue;

        // Get new projection on the curve
        m_previousPositions[i] += (Real) m_displacements[i];
        if(!this->getCurvAbsOfProjection(x2[i].getCenter(), x1, m_previousPositions[i], projectionTolerance))
            continue;
        m_projected[i] = true;

        // Position and frame on the curve
        interpolation->getBeamAtCurvAbs(m_previousPositions[i], beam, baryCoord);
        unsigned int node0, node1;
        interpolation->getNodeIndices(beam, node0, node1);
        interpolation->computeTransform(beam, node0, node1, Tnode0, Tnode1, x1free.ref());
        interpolation->InterpolateTransformUsingSpline(Tresult, baryCoord, Tnode0, Tnode1, interpolation->getLength(beam));
        Pos p = Tresult.getOrigin();
        Pos dir0, dir1, dir2;
        Rot rot = Tresult.getOrientation();
        dir0 = rot.rotate(Pos(1,0,0));
        dir1 = rot.rotate(Pos(0,1,0));
        dir2 = rot.rotate(Pos(0,0,1));

        // Compute violations
        Pos violation = p - x2free[i].getCenter();
        m_violations.push_back(violation * dir1);
        m_violations.push_back(violation * dir2);
        m_violations.push_back(violation * dir0);

        // Define the constraint
        SpatialVector sv0, sv1;
        Vec3 nullRot(0,0,0);

        for (const Pos& dir : {dir1, dir2, dir0})
        {
            if (!oneWay)
            {
                MatrixDerivRowIterator c1_it = c1.wref().writeLine(m_cid + m_nbConstraints);
                interpolation->MapForceOnNodeUsingSpline(beam, baryCoord, Pos(0,0,0), x1, dir, sv0, sv1);
                c1_it.addCol(node0, Vec6(sv0.getForce(), sv0.getTorque()));
                c1_it.addCol(node1, Vec6(sv1.getForce(), sv1.getTorque()));
            }
            MatrixDerivRowIterator c2_it = c2.wref().writeLine(m_cid + m_nbConstraints);
            c2_it.addCol(i, Deriv(-dir, nullRot));
            m_nbConstraints++;
        }
    }

    constraintId += m_nbConstraints;
}


template<class DataTypes>
void AdaptiveBeamSlidingConstraint<DataTypes>::getConstraintViolation(const ConstraintParams* cParams,
                                                               BaseVector *v, const
                                                               DataVecCoord &x1, const DataVecCoord &x2,
                                                               const DataVecDeriv &v1, const DataVecDeriv &v2)
{
    SOFA_UNUSED(cParams);
    SOFA_UNUSED(x1);
    SOFA_UNUSED(x2);
    SOFA_UNUSED(v1);
    SOFA_UNUSED(v2);

    if (!isReady())
        return;

    unsigned int nb = m_violations.size();
    for(unsigned int i=0; i<nb; i++)
        v->set(m_cid+i, m_violations[i]);
}


template<class DataTypes>
void AdaptiveBeamSlidingConstraint<DataTypes>::getConstraintResolution(const ConstraintParams* cParams,
                                                                std::vector<ConstraintResolution*>& resTab,
                                                                unsigned int& offset)
{
    SOFA_UNUSED(cParams);

    if (!isReady())
        return;

    unsigned int nb = mstate2->getSize();
    for(unsigned int i=0; i<nb; i++)
    {
        if(!m_projected[i]) continue;

        resTab[offset] = new AdaptiveBeamSlidingConstraintResolution(&m_displacements[i]);
        offset += 3;
    }
}


template<class DataTypes>
void AdaptiveBeamSlidingConstraint<DataTypes>::draw(const VisualParams* vparams)
{
    if (!vparams->displayFlags().getShowInteractionForceFields() || !isReady()) return;
    
    vparams->drawTool()->saveLastState();

    ReadAccessor<Data<VecCoord> > x = mstate2->read(sofa::core::vec_id::read_access::position);
    sofa::type::Vec3 point;
    std::vector< sofa::type::Vec3 > points;
    std::vector< sofa::type::RGBAColor> colors;

    points.reserve(x.size());
    colors.reserve(x.size());

    for (sofa::Size i = 0; i < x.size(); i++)
    {
        point = DataTypes::getCPos(x[i]);
        points.push_back(point);
        
        if (m_projected[i])
            colors.emplace_back(0.0f, 1.0f, 0.0f, 1.0f);
        else
            colors.emplace_back(0.0f, 1.0f, 1.0f, 1.0f);
    }
    vparams->drawTool()->drawPoints(points, 10.f, colors);

    vparams->drawTool()->restoreLastState();
}


template<class DataTypes>
bool ProjectionSearch<DataTypes>::doSearch(Real& result)
{
    initSearch(m_e);

    while (m_totalIterations < m_interpolation->getNumBeams() + 10 && m_dichotomicIterations < 10)
    {
        m_totalIterations++;
        m_dichotomicIterations++;

        // We will compute 10 samples
        range = m_segEnd - m_segStart;
        rangeSampling = range / s_sampling;
        for (unsigned int i = 0; i <= s_sampling; i++)
        {
            Real curvAbs = m_segStart + rangeSampling * (Real)i;
            m_distTab[i] = computeDistAtCurvAbs(curvAbs);
        }
        unsigned int minIndex = std::min_element(m_distTab, m_distTab + s_sampling + 1) - m_distTab;	// Where is the minimum
        m_e = m_segStart + rangeSampling * minIndex;
        if (testForProjection(m_e))
        {
            result = m_e;
            return true;
        }

        // If the minium is at one extremity, change beam
        if (minIndex == 0)
            changeCurrentBeam(m_beamIndex - 1);
        else if (minIndex == s_sampling)
            changeCurrentBeam(m_beamIndex + 1);
        else
        {	// We continue the search with a smaller interval (keeping only 3 points)
            m_segStart = m_e - rangeSampling;
            m_segEnd = m_e + rangeSampling;
        }
    }

    result = m_e;
    return testForProjection(result);
}

template<class DataTypes>
void ProjectionSearch<DataTypes>::initSearch(Real curvAbs)
{
    m_e = curvAbs;
    if (m_e < 0)
    {
        m_beamIndex = 0;
    }
    else if (m_e > m_interpolation->getRestTotalLength())
    {
        m_beamIndex = m_interpolation->getNumBeams() - 1;
    }
    else
    {
        Real baryCoord;
        m_interpolation->getBeamAtCurvAbs(m_e, m_beamIndex, baryCoord);
    }

    m_searchDirection = 0;
    m_interpolation->getAbsCurvXFromBeam(m_beamIndex, m_beamStart, m_beamEnd);
    m_segStart = m_beamStart;
    m_segEnd = m_beamEnd;
    m_interpolation->getSplinePoints(m_beamIndex, m_x, P0, P1, P2, P3);
}

template<class DataTypes>
bool ProjectionSearch<DataTypes>::changeCurrentBeam(int index)
{
    // If at the end of the thread
    if (index < 0)
    {
        m_segEnd = m_segStart + rangeSampling;
        return false;
    }
    else if (index > static_cast<int>(m_interpolation->getNumBeams()) - 1)
    {
        m_segStart = m_segEnd - rangeSampling;
        return false;
    }

    int dir = index - m_beamIndex;
    if (m_searchDirection * dir < 0)
    {	// Changing the direction of search means we are looking for a point near an extremity
        // We know we are looking for a point inside the interval [0.9;1.1]
        // but the ranges for each beam can be different
        Real nStart, nEnd;
        m_interpolation->getAbsCurvXFromBeam(index, nStart, nEnd);
        Real nRangeSampling = (nEnd - nStart) / s_sampling;

        if (dir < 0)
        {
            m_segStart = m_beamStart - nRangeSampling;
            m_segEnd = m_beamStart + rangeSampling;
        }
        else
        {
            m_segStart = m_beamEnd - rangeSampling;
            m_segEnd = m_beamEnd + nRangeSampling;
        }
        return false;
    }


    if (dir < 0)
        m_searchDirection = -1;
    else if (dir > 0)
        m_searchDirection = 1;

    // Really changing beam
    m_beamIndex = index;
    m_interpolation->getAbsCurvXFromBeam(m_beamIndex, m_beamStart, m_beamEnd);
    m_segStart = m_beamStart;
    m_segEnd = m_beamEnd;
    m_interpolation->getSplinePoints(m_beamIndex, m_x, P0, P1, P2, P3);
    m_dichotomicIterations = 0;

    return true;
}

template<class DataTypes>
typename ProjectionSearch<DataTypes>::Real ProjectionSearch<DataTypes>::computeDistAtCurvAbs(Real curvAbs)
{
    if (curvAbs >= m_beamStart && curvAbs <= m_beamEnd)
    {	// We can use the control points we saved
        Real bx = (curvAbs - m_beamStart) / (m_beamEnd - m_beamStart), bx2 = bx * bx, bx3 = bx2 * bx;
        Real obx = 1 - bx, obx2 = obx * obx, obx3 = obx2 * obx;
        Vec3 P = P0 * obx3 + P1 * 3 * bx * obx2 + P2 * 3 * bx2 * obx + P3 * bx3;

        return (m_target - P).norm();
    }
    else
    {
        // TODO(dmarchal 2017-05-17) Please specify who/when this will be done
        // TODO : save all the control points so we don't have to compute them again
        Real bx;
        unsigned int index;
        Vec3 tP0, tP1, tP2, tP3;
        m_interpolation->getBeamAtCurvAbs(curvAbs, index, bx);
        m_interpolation->getSplinePoints(index, m_x, tP0, tP1, tP2, tP3);
        Real bx2 = bx * bx, bx3 = bx2 * bx;
        Real obx = 1 - bx, obx2 = obx * obx, obx3 = obx2 * obx;
        Vec3 P = tP0 * obx3 + tP1 * 3 * bx * obx2 + tP2 * 3 * bx2 * obx + tP3 * bx3;

        return (m_target - P).norm();
    }
}

template<class DataTypes>
bool ProjectionSearch<DataTypes>::testForProjection(Real curvAbs)
{
    Real bx;
    unsigned int index;
    Vec3 tP0, tP1, tP2, tP3;
    m_interpolation->getBeamAtCurvAbs(curvAbs, index, bx);
    m_interpolation->getSplinePoints(index, m_x, tP0, tP1, tP2, tP3);
    Real bx2 = bx * bx, bx3 = bx2 * bx;
    Real obx = 1 - bx, obx2 = obx * obx, obx3 = obx2 * obx;
    Vec3 P = tP0 * obx3 + tP1 * 3 * bx * obx2 + tP2 * 3 * bx2 * obx + tP3 * bx3;
    Vec3 dP = tP0 * (-3 * obx2) + tP1 * (3 - 12 * bx + 9 * bx2) + tP2 * (6 * bx - 9 * bx2) + tP3 * (3 * bx2);
    Real f_x = dot((m_target - P), dP);

    if (fabs(f_x) / dP.norm() < m_tolerance)
        return true;

    return false;
}


} // namespace beamadapter


