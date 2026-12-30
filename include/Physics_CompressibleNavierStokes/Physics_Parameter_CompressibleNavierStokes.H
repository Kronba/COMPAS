// SPDX-License-Identifier: GPL-3.0-or-later WITH GPL-3.0-linking-exception
// Copyright (C) 2026 The Regents of the University of Michigan
// This file is part of COMPAS, free software under the GNU General Public License,
// version 3 or later, with an additional permission under section 7. It comes with
// ABSOLUTELY NO WARRANTY. See COPYRIGHT and LICENSE for details.

#ifndef Physics_Parameter_CompressibleNavierStokes_H_
#define Physics_Parameter_CompressibleNavierStokes_H_

#include<AMReX_ParmParse.H>
#include<Macros.H>
#if (PHYSICS==COMPRESSIBLE)

enum class Riemann : int {
    LLF,
    HLL,
    HLLC
};

struct Physics_Parameter
{
    Riemann RiemannSolver = Riemann::HLLC;
    int ID_Riemann = 2;

    //Read parameters from the inputs file
    void Initialize ()
    {
        amrex::ParmParse pp("Physics");
    };
};

#endif
#endif