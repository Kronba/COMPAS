// SPDX-License-Identifier: GPL-3.0-or-later WITH GPL-3.0-linking-exception
// Copyright (C) 2026 The Regents of the University of Michigan
// This file is part of COMPAS, free software under the GNU General Public License,
// version 3 or later, with an additional permission under section 7. It comes with
// ABSOLUTELY NO WARRANTY. See COPYRIGHT and LICENSE for details.

#ifndef VARIABLES_CompressibleNavierStokes_H_
#define VARIABLES_CompressibleNavierStokes_H_

// #include "Physics.H"
#include <Macros.H>
#include <Parm.H>
#include <Tools.H>

#if (PHYSICS == COMPRESSIBLE)

/* Define the variable names */
inline Vector<std::string> vnamesC = {"rho",AMREX_D_DECL("rho_u", "rho_v", "rho_w"), "rho_E"};/**<Three-dimensional conservative variables*/
inline Vector<std::string> vnamesD = {"rho","rho_u","rho_v","rho_w","rho_E", "u", "v", "w", "P","T","c","Mach","vorticity_mag","q_criterion","lambda2"};/**<Available output variables*/

enum StateIndex{
    INDEX_Mass      = 0,
    AMREX_D_DECL(
    INDEX_MomentumX = 1,
    INDEX_MomentumY = 2,
    INDEX_MomentumZ = 3),
    INDEX_Energy    = 1+AMREX_SPACEDIM
};/**< Enumerator for variable indices */

#endif
#endif