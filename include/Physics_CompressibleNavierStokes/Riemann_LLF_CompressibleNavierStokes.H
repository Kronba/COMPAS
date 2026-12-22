// SPDX-License-Identifier: GPL-3.0-or-later WITH GPL-3.0-linking-exception
// Copyright (C) 2026 The Regents of the University of Michigan
// This file is part of COMPAS, free software under the GNU General Public License,
// version 3 or later, with an additional permission under section 7. It comes with
// ABSOLUTELY NO WARRANTY. See COPYRIGHT and LICENSE for details.

#ifndef COMPAS_RIEMANN_LLF_COMPRESSIBLENAVIERSTOKES_H
#define COMPAS_RIEMANN_LLF_COMPRESSIBLENAVIERSTOKES_H

#include<Macros.H>
#if(PHYSICS==COMPRESSIBLE)

AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
void Riemann_LLF(amrex::Array<amrex::Real,NSTATE>& Flux_Riemann,
                 amrex::Real& cmax,
                 amrex::Array<amrex::Real,NSTATE> const& ConservativeL,
                 amrex::Array<amrex::Real,NSTATE> const& ConservativeR,
                 amrex::Real const& gamma,
                 int ID_Dimension)
{
    amrex::Array<amrex::Real,NSTATE> PrimitiveL;
    Conservative2Primitive(PrimitiveL,
                           ConservativeL,
                           gamma);

    amrex::Array<amrex::Real,NSTATE> PrimitiveR;
    Conservative2Primitive(PrimitiveR,
                           ConservativeR,
                           gamma);

    amrex::Array<amrex::Real,NSTATE> FluxL;
    Conservative2Flux(FluxL,
                      ConservativeL,
                      gamma,
                      ID_Dimension);

    amrex::Array<amrex::Real,NSTATE> FluxR;
    Conservative2Flux(FluxR,
                      ConservativeR,
                      gamma,
                      ID_Dimension);

    amrex::Real rhoL;
    AMREX_D_TERM( amrex::Real uL;,
                  amrex::Real vL;,
                  amrex::Real wL );
    amrex::Real pL;
    Primitive2State(rhoL,
       AMREX_D_DECL(uL, vL, wL),
                    pL,
                    PrimitiveL);

    amrex::Real rhoR;
    AMREX_D_TERM( amrex::Real uR;,
                  amrex::Real vR;,
                  amrex::Real wR );
    amrex::Real pR;
    Primitive2State(rhoR,
       AMREX_D_DECL(uR, vR, wR),
                    pR,
                    PrimitiveR);

    amrex::Real cL = std::sqrt(gamma*pL/rhoL);
    amrex::Real cR = std::sqrt(gamma*pR/rhoR);

    amrex::Real VL;
    amrex::Real VR;
	//x
    if (ID_Dimension == 0){
        VL = uL;
        VR = uR;
    }
#if (AMREX_SPACEDIM > 1)
    //y
    else if (ID_Dimension == 1){
        VL = vL;
        VR = vR;
    }
#endif
#if (AMREX_SPACEDIM > 2)
    //z
    else if (ID_Dimension == 2){
        VL = wL;
        VR = wR;
    }
#endif

    amrex::Real Lambda = std::max( std::abs(VL) + cL, std::abs(VR) + cR );
    for (int i_State = 0; i_State < NSTATE; ++i_State){
        Flux_Riemann[i_State] = ( FluxL[i_State] + FluxR[i_State] - Lambda*(ConservativeR[i_State] - ConservativeL[i_State]) )/2.0;
    }

    cmax = std::max(cL + std::sqrt(AMREX_D_TERM(uL*uL, + vL*vL, + wL*wL)), cR + std::sqrt(AMREX_D_TERM(uR*uR, + vR*vR, + wR*wR)));
}

#endif

#endif //COMPAS_RIEMANN_LLF_COMPRESSIBLENAVIERSTOKES_H