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

#include <BeamAdapter/component/constraint/ProjectionSearch.h>

#include <algorithm>

namespace beamadapter
{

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
