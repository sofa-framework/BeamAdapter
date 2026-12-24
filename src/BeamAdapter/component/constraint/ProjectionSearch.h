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

#include <BeamAdapter/config.h>
#include <BeamAdapter/component/BaseBeamInterpolation.h>

#include <sofa/defaulttype/RigidTypes.h>

namespace beamadapter
{

/*! Search of the projection of a point on the beams: samples of the current beam are compared, then of a smaller interval around
 *  the closest one, or of the next beam if it is at an extremity, for now an unoptimized brute force approach.
 */
template<class DataTypes>
class ProjectionSearch
{
public:
    typedef typename DataTypes::VecCoord VecCoord;
    typedef typename DataTypes::Coord Coord;
    typedef typename Coord::value_type Real;

    typedef type::Vec<3, Real> Vec3;

    /**
     * @brief Default Constructor.
     */
    ProjectionSearch(BaseBeamInterpolation<DataTypes>* inter, const Vec3& x_input, const VecCoord& vecX, Real& xcurv_output, const Real& tol)
        : m_interpolation(inter),
        m_x(vecX),
        m_target(x_input),
        m_tolerance(tol),
        m_totalIterations(0),
        m_dichotomicIterations(0),
        m_searchDirection(0),
        m_e(xcurv_output)
    {}

    BaseBeamInterpolation<DataTypes>* m_interpolation; 			///< The interpolation using this class
    const VecCoord& m_x;											///< The positions of the beams we are working on*/
    Vec3 m_target;												///< The point to be projected on the curve*/
    Real m_tolerance;												///< Tolerance for the end of the search (projection of the estimation on the tangent is < than tolerance)*/
    unsigned int m_beamIndex{0};								///< The current beam for the search
    unsigned int m_totalIterations;											///< # of iterations (including beam changes)
    unsigned int m_dichotomicIterations;										///< # of iterations for the current beam
    int m_searchDirection;										///< When we change beam, which direction is it ?
    Real m_e;													///< Current estimation of the abscissa of the projection
    Real m_beamStart, m_beamEnd;									///< Abscissa of the current beam extremities
    Real m_segStart, m_segEnd;										///< Abscissa of the current search segment extremities
    Real range, rangeSampling;									    ///< The length of the current search segment, and the distance between 2 sampling points
    Vec3 P0, P1, P2, P3;											    ///< Current beam control points

    //TODO(dmarchal 2017-05-17) Je ne suis pas sur du tout de la robustesse de ce code.
    //Pourquoi s_sampling n'est pas une constexpr ?
    static const unsigned int s_sampling{ 10 };    				    ///< How many points do we consider each step ? (at least > 3 or it will never converge)
    Real m_distTab[s_sampling + 1];									///< Array of distances

    bool doSearch(Real& result);
    void initSearch(Real curvAbs);
    bool changeCurrentBeam(int index);
    Real computeDistAtCurvAbs(Real curvAbs);
    bool testForProjection(Real curvAbs);
};


#if !defined(SOFA_PLUGIN_BEAMADAPTER_PROJECTIONSEARCH_CPP)
extern template class SOFA_BEAMADAPTER_API ProjectionSearch<sofa::defaulttype::Rigid3Types>;
#endif

} // namespace beamadapter
