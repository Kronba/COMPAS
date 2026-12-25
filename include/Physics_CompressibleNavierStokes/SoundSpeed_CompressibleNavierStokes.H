// SPDX-License-Identifier: GPL-3.0-or-later WITH GPL-3.0-linking-exception
// Copyright (C) 2026 The Regents of the University of Michigan
// This file is part of COMPAS, free software under the GNU General Public License,
// version 3 or later, with an additional permission under section 7. It comes with
// ABSOLUTELY NO WARRANTY. See COPYRIGHT and LICENSE for details.

#ifndef SoundSpeed_CompressibleNavierStokes_H_
#define SoundSpeed_CompressibleNavierStokes_H_

#include<Macros.H>
#if (PHYSICS==COMPRESSIBLE)

// ((A+1) p + B)/A = gamma (p + pinf), which is rho c^2 of the phase for the stiffened gas and
// (1 - b rho) rho c^2 for NASG
AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
void SoundSpeed(amrex::Real& c,
                amrex::Real const& p,
                amrex::Real const& rho,
                Parm const& EOS_Parameter)
{
    amrex::Real EOS_AP = EOS_Parameter.A;
    amrex::Real EOS_BP = EOS_Parameter.B;
    amrex::Real EOS_b  = EOS_Parameter.C;
    // NASG: phi = 1.0 - b rho multiplies A or B
    amrex::Real Phi = NASG_Phi(1.0, rho, EOS_b);

    c = std::sqrt(( (EOS_AP + 1.0)*p + EOS_BP )/(EOS_AP*Phi*rho));
}

#endif
#endif