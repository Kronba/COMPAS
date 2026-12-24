// SPDX-License-Identifier: GPL-3.0-or-later WITH GPL-3.0-linking-exception
// Copyright (C) 2026 The Regents of the University of Michigan
// This file is part of COMPAS, free software under the GNU General Public License,
// version 3 or later, with an additional permission under section 7. It comes with
// ABSOLUTELY NO WARRANTY. See COPYRIGHT and LICENSE for details.

#ifndef Conservative2Primitive_CompressibleNavierStokes_H_
#define Conservative2Primitive_CompressibleNavierStokes_H_

#include<Macros.H>
#if (PHYSICS==COMPRESSIBLE)

AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
void Conservative2Primitive(amrex::Array<amrex::Real,NSTATE>& Primitive,
                            amrex::Array<amrex::Real,NSTATE> const& Conservative,
                            Parm const& EOS_Parameter)
{
    amrex::Real rho;
    AMREX_D_TERM( amrex::Real rho_u;, 
                  amrex::Real rho_v;, 
                  amrex::Real rho_w );
    amrex::Real rho_E;
    Conservative2State(rho,
          AMREX_D_DECL(rho_u, rho_v, rho_w),
                       rho_E,
                       Conservative);
    
    AMREX_D_TERM( amrex::Real u = rho_u/rho;,
                  amrex::Real v = rho_v/rho;,
                  amrex::Real w = rho_w/rho );
    amrex::Real rho_e = rho_E - (0.5)*rho*( AMREX_D_TERM( u*u,
                                                         +v*v,
                                                         +w*w ) );
    
    bool PressureBase = true;//Pressure
    bool OutputInternalEnergy = false;//From rho_e to Pressure
    amrex::Real p;
    EquationOfState(p,
                    rho_e, rho,
                    EOS_Parameter,
                    PressureBase, OutputInternalEnergy);
    
    State2Primitive(Primitive,
                    rho,
       AMREX_D_DECL(u, v, w),
                    p);
    
}

#endif
#endif