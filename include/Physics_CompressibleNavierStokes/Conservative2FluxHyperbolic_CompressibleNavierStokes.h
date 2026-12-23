// SPDX-License-Identifier: GPL-3.0-or-later WITH GPL-3.0-linking-exception
// Copyright (C) 2026 The Regents of the University of Michigan
// This file is part of COMPAS, free software under the GNU General Public License,
// version 3 or later, with an additional permission under section 7. It comes with
// ABSOLUTELY NO WARRANTY. See COPYRIGHT and LICENSE for details.

#ifndef COMPAS_CONSERVATIVE2FLUXHYPERBOLIC_COMPRESSIBLENAVIERSTOKES_H
#define COMPAS_CONSERVATIVE2FLUXHYPERBOLIC_COMPRESSIBLENAVIERSTOKES_H

#include<Macros.H>
#if (PHYSICS==COMPRESSIBLE)

AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
void Conservative2FluxHyperbolic(int i, int j, int k,
                                 amrex::Array<amrex::Real,NSTATE>& Flux,
                                 amrex::Real& cmax,
                                 amrex::Array4<amrex::Real const> const& Conservative,
                                 amrex::Real const& gamma,
                                 int ID_Dimension)
{
    amrex::Array<amrex::Real,NSTATE> ConservativeL;
    amrex::Array<amrex::Real,NSTATE> ConservativeR;
    Reconstruction2FaceLR_Conservative_MUSCL(i, j, k,
                                             ConservativeL, ConservativeR,
                                             Conservative,
                                             gamma,
                                             ID_Dimension);

    Riemann_LLF(Flux, cmax,
                ConservativeL, ConservativeR,
                gamma,
                ID_Dimension);
}

#endif
#endif //COMPAS_CONSERVATIVE2FLUXHYPERBOLIC_COMPRESSIBLENAVIERSTOKES_H