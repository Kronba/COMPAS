// SPDX-License-Identifier: GPL-3.0-or-later WITH GPL-3.0-linking-exception
// Copyright (C) 2026 The Regents of the University of Michigan
// This file is part of COMPAS, free software under the GNU General Public License,
// version 3 or later, with an additional permission under section 7. It comes with
// ABSOLUTELY NO WARRANTY. See COPYRIGHT and LICENSE for details.

#ifndef COMPAS_RECONSTRUCTION2FACELR_CONSERVATIVE_MUSCL_COMPRESSIBLENAVIERSTOKES_H
#define COMPAS_RECONSTRUCTION2FACELR_CONSERVATIVE_MUSCL_COMPRESSIBLENAVIERSTOKES_H

#include<Macros.H>
#if (PHYSICS==COMPRESSIBLE)

AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
void Reconstruction2FaceLR_Conservative_MUSCL(int i, int j, int k,
                                              amrex::Array<amrex::Real,NSTATE>& ConservativeL,
                                              amrex::Array<amrex::Real,NSTATE>& ConservativeR,
                                              amrex::Array4<amrex::Real const> const& Conservative,
                                              amrex::Real const& gamma,
                                              int ID_Dimension)
{
    amrex::Array<amrex::Real,NSTATE> Conservative_mm;
    amrex::Array<amrex::Real,NSTATE> Conservative_m;
    amrex::Array<amrex::Real,NSTATE> Conservative_c;
    amrex::Array<amrex::Real,NSTATE> Conservative_p;
    for (int iState = 0; iState < NSTATE; iState++)
    {
        Conservative_c[iState] = Conservative(i,j,k,iState);
        if (ID_Dimension == 0){
            Conservative_mm[iState] = Conservative(i-2,j,k,iState);
            Conservative_m [iState] = Conservative(i-1,j,k,iState);
            Conservative_p [iState] = Conservative(i+1,j,k,iState);
        }
        else if (ID_Dimension == 1){
            Conservative_mm[iState] = Conservative(i,j-2,k,iState);
            Conservative_m [iState] = Conservative(i,j-1,k,iState);
            Conservative_p [iState] = Conservative(i,j+1,k,iState);
        }
        else if (ID_Dimension == 2){
            Conservative_mm[iState] = Conservative(i,j,k-2,iState);
            Conservative_m [iState] = Conservative(i,j,k-1,iState);
            Conservative_p [iState] = Conservative(i,j,k+1,iState);
        }
    }
    Reconstruction2FaceLR_Conservative_MUSCL(ConservativeL, ConservativeR,
                                             Conservative_mm, Conservative_m, Conservative_c, Conservative_p,
                                             gamma);
}

#endif
#endif //COMPAS_RECONSTRUCTION2FACELR_CONSERVATIVE_MUSCL_COMPRESSIBLENAVIERSTOKES_H