// SPDX-License-Identifier: GPL-3.0-or-later WITH GPL-3.0-linking-exception
// Copyright (C) 2026 The Regents of the University of Michigan
// This file is part of COMPAS, free software under the GNU General Public License,
// version 3 or later, with an additional permission under section 7. It comes with
// ABSOLUTELY NO WARRANTY. See COPYRIGHT and LICENSE for details.

#ifndef Conservative2Flux_CompressibleNavierStokes_H_
#define Conservative2Flux_CompressibleNavierStokes_H_

#include<Macros.H>
#if (PHYSICS==COMPRESSIBLE)

AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
void Conservative2Flux(amrex::Array<amrex::Real,NSTATE>& Flux,
                       amrex::Array<amrex::Real,NSTATE> const& Conservative,
                       Parm const& EOS_Parameter,
                       int ID_Dimension)
{
    amrex::Array<amrex::Real,NSTATE> Primitive;
    Conservative2Primitive(Primitive,
                           Conservative,
                           EOS_Parameter);
    
    amrex::Real rho;
    AMREX_D_TERM( amrex::Real u;,
                  amrex::Real v;,
                  amrex::Real w );
    amrex::Real p;
    Primitive2State(rho,
       AMREX_D_DECL(u, v, w),
                    p,
                    Primitive);

    AMREX_D_TERM( amrex::Real rho_u;,
                  amrex::Real rho_v;,
                  amrex::Real rho_w );
    amrex::Real rho_E;
    Conservative2State(rho,
          AMREX_D_DECL(rho_u, rho_v, rho_w),
                       rho_E,
                       Conservative);
    
    amrex::Real V;
    //x
    if (ID_Dimension == 0){
        V = u;
    }
#if (AMREX_SPACEDIM > 1)
    //y
    else if (ID_Dimension == 1){
        V = v;
    }
#endif
#if (AMREX_SPACEDIM > 2)    
    //z
    else if (ID_Dimension == 2){
        V = w;
    }
#endif

    Component2Vector(Flux,
                     rho*V,
        AMREX_D_DECL(rho_u*V, rho_v*V, rho_w*V),
                     (rho_E + p)*V);
    Flux[INDEX_MomentumX+ID_Dimension] += p;
}

#endif
#endif