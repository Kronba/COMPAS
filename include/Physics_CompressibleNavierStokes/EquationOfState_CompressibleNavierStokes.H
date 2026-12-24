// SPDX-License-Identifier: GPL-3.0-or-later WITH GPL-3.0-linking-exception
// Copyright (C) 2026 The Regents of the University of Michigan
// This file is part of COMPAS, free software under the GNU General Public License,
// version 3 or later, with an additional permission under section 7. It comes with
// ABSOLUTELY NO WARRANTY. See COPYRIGHT and LICENSE for details.

#ifndef EquationOfState_CompressibleNavierStokes_H_
#define EquationOfState_CompressibleNavierStokes_H_

#include<Macros.H>
#if (PHYSICS==COMPRESSIBLE)

AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
void EquationOfState(amrex::Real& Output,
                     amrex::Real const& Input,
                     amrex::Real const& rho,
                     Parm const& EOS_Parameter,
                     bool PressureBase,
                     bool OutputInternalEnergy)
{
    amrex::Real EOS_AP = EOS_Parameter.A;
    amrex::Real EOS_BP = EOS_Parameter.B;
    amrex::Real EOS_CT = EOS_Parameter.cv;
    amrex::Real EOS_D  = EOS_Parameter.D;
    amrex::Real EOS_b  = EOS_Parameter.C;
    amrex::Real EOS_BT = EOS_BP/(1.0 + EOS_AP);
    // NASG: phi = 1.0 - b rho multiplies A or B
    amrex::Real Phi = NASG_Phi(1.0, rho, EOS_b);
    
    //Pressure-Based EOS
    if (PressureBase){
        //From Pressure to rho_e
        if (OutputInternalEnergy){
            Output = Phi*EOS_AP*Input + Phi*EOS_BP + rho*EOS_D;
        }
        //From rho_e to p
        else{
            Output = (Input - rho*EOS_D - Phi*EOS_BP)/(Phi*EOS_AP);
        }
    }
    //Temperature-Based EOS
    else{
        //From Temperature to rho_e
        if (OutputInternalEnergy){
            Output = rho*EOS_CT*Input + Phi*EOS_BT + rho*EOS_D;
        }
        //From rho_e to T
        else{
           Output = (Input - rho*EOS_D - Phi*EOS_BT)/(rho*EOS_CT);
        }
    }
}

#endif
#endif