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
#include <BeamAdapter/component/constraint/AdaptiveBeamSlidingConstraintResolution.h>

namespace beamadapter
{

AdaptiveBeamSlidingConstraintResolution::AdaptiveBeamSlidingConstraintResolution(SReal* sliding)
    : ConstraintResolution(3)
     ,m_slidingDisp(sliding)
{
}

void AdaptiveBeamSlidingConstraintResolution::resolution(int line, SReal** w, SReal* d, SReal* force, SReal* dfree)
{
    SOFA_UNUSED(dfree);
    const SReal f[2] = {force[line], force[line+1]};

    // there is no compliance in a direction where neither the beam nor the point can move
    if (w[line][line] != 0.0_sreal)
        force[line] -= d[line] / w[line][line];
    d[line+1] += w[line+1][line] * (force[line]-f[0]);
    if (w[line+1][line+1] != 0.0_sreal)
        force[line+1] -= d[line+1] / w[line+1][line+1];
    d[line+2] += w[line+2][line] * (force[line]-f[0]) + w[line+2][line+1] * (force[line+1]-f[1]);
}

void AdaptiveBeamSlidingConstraintResolution::init(int line, SReal** w, SReal* force)
{
    SOFA_UNUSED(force);
    m_slidingW = w[line+2][line+2];
}

void AdaptiveBeamSlidingConstraintResolution::store(int line, SReal* force, bool convergence)
{
    SOFA_UNUSED(convergence);
    if(m_slidingDisp)
        *m_slidingDisp = force[line+2] * m_slidingW;
}

} // namespace beamadapter
