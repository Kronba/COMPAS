// SPDX-License-Identifier: GPL-3.0-or-later WITH GPL-3.0-linking-exception
// Copyright (C) 2026 The Regents of the University of Michigan
// This file is part of COMPAS, free software under the GNU General Public License,
// version 3 or later, with an additional permission under section 7. It comes with
// ABSOLUTELY NO WARRANTY. See COPYRIGHT and LICENSE for details.

#ifndef FVM_Conservative2FluxHyperbolic_K_CompressibleNavierStokes_H_
#define FVM_Conservative2FluxHyperbolic_K_CompressibleNavierStokes_H_

#include<Macros.H>
#if (PHYSICS==COMPRESSIBLE)

AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
void FVM_Conservative2FluxHyperbolic_K(int i, int j, int k,
                                       amrex::Array<amrex::Real,NSTATE>& Flux,
                                       amrex::Real& cmax,
                                       amrex::Array4<amrex::Real const> const& Conservative,
                                       Parm const& EOS_Parameter,
                                       amrex::Array<amrex::Real, AMREX_SPACEDIM> const& dx,
                                       int ID_Dimension,
                                       FiniteVolume_Parameter const& FiniteVolume_Parm,
                                       Physics_Parameter const& Physics_Parm)
{
    int ID_Bound   = FiniteVolume_Parm.ID_Bound;
    int ID_WENO    = FiniteVolume_Parm.ID_WENO;
    int ID_Limiter = FiniteVolume_Parm.ID_Limiter;
    int ID_Poly    = FiniteVolume_Parm.ID_Poly;
    int ID_Quad   = FiniteVolume_Parm.ID_Quad;

    int ID_Riemann = Physics_Parm.ID_Riemann;


    amrex::Array<amrex::Real,NSTATE> ConservativeL;
    amrex::Array<amrex::Real,NSTATE> ConservativeR;
    if (ID_Bound == 0){
        if (ID_Quad){
/*
            if (!ID_WENO){
                amrex::Abort("[Error] Quadrature only defined for WENO5!\n");
            }
            FVM_Reconstruction2FaceLR_Conservative_WENO5_Quad_K(i, j, k,
                                                                Flux, Vel, cmax,
                                                                Conservative,
                                                                EOS_Parameter,
                                                                ID_Dimension,
                                                                ID_K, 
                                                                ID_Riemann);
*/
        } else {
            FVM_Reconstruction2FaceLR_Conservative_K(i, j, k,
                                                     ConservativeL, ConservativeR,
                                                     Conservative,
                                                     EOS_Parameter,
                                                     dx[ID_Dimension],
                                                     ID_Dimension, ID_WENO, ID_Limiter, ID_Poly);
        }
    }
    else if (ID_Bound == 1){
/*
        if (ID_WENO == 1){
            FVM_Reconstruction2FaceLR_Conservative_WENO5BP_K(i, j, k,
                                                             ConservativeL, ConservativeR,
                                                             Conservative,
                                                             EOS_Parameter,
                                                             ID_Dimension, ID_Poly);
        }
        else{
            FVM_Reconstruction2FaceLR_Conservative_MUSCLBP_K(i, j, k,
                                                             ConservativeL, ConservativeR,
                                                             Conservative,
                                                             EOS_Parameter,
                                                             dx[ID_Dimension],
                                                             ID_Dimension, ID_Limiter);
        }
*/
    }

    //Flux_Hyperbolic
    RiemannSolver(Flux, cmax,
                  ConservativeL, ConservativeR,
                  EOS_Parameter,
                  ID_Dimension, ID_Riemann);
    
}

#endif
#endif