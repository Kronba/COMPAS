// SPDX-License-Identifier: GPL-3.0-or-later WITH GPL-3.0-linking-exception
// Copyright (C) 2026 The Regents of the University of Michigan
// This file is part of COMPAS, free software under the GNU General Public License,
// version 3 or later, with an additional permission under section 7. It comes with
// ABSOLUTELY NO WARRANTY. See COPYRIGHT and LICENSE for details.

#ifndef RiemannSolver_CompressibleNavierStokes_H_
#define RiemannSolver_CompressibleNavierStokes_H_

#include<Macros.H>
#if (PHYSICS==COMPRESSIBLE)

template <typename TF, typename TU>
AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
void RiemannSolver(TF& Flux_Riemann,
                   amrex::Real& cmax,
                   TU const& ConservativeL,
                   TU const& ConservativeR,
                   Parm const& EOS_Parameter,
                   int ID_Dimension,
                   int ID_Riemann)
{
    //LLF
    if (ID_Riemann == 0){
        Riemann_LLF(Flux_Riemann, cmax,
                    ConservativeL, ConservativeR,
                    EOS_Parameter,
                    ID_Dimension);
    }
    //HLL
    else if (ID_Riemann == 1){
        Riemann_HLL(Flux_Riemann, cmax,
                    ConservativeL, ConservativeR,
                    EOS_Parameter, ID_Dimension);
    }
    //HLLC
    else if (ID_Riemann == 2){
        Riemann_HLLC(Flux_Riemann, cmax,
                     ConservativeL, ConservativeR,
                     EOS_Parameter,
                     ID_Dimension);
    }
}

#endif
#endif