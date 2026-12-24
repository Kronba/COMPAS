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
                amrex::Real const& EOS_AP,
                amrex::Real const& EOS_BP)
{
    c = std::sqrt(( (EOS_AP + 1.0)*p + EOS_BP )/(rho*EOS_AP));
}

#endif
#endif