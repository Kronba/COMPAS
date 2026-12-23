// SPDX-License-Identifier: GPL-3.0-or-later WITH GPL-3.0-linking-exception
// Copyright (C) 2026 The Regents of the University of Michigan
// This file is part of COMPAS, free software under the GNU General Public License,
// version 3 or later, with an additional permission under section 7. It comes with
// ABSOLUTELY NO WARRANTY. See COPYRIGHT and LICENSE for details.

#ifndef COMPAS_RECONSTRUCTION2FACE_MUSCL_COMPRESSIBLENAVIERSTOKES_H
#define COMPAS_RECONSTRUCTION2FACE_MUSCL_COMPRESSIBLENAVIERSTOKES_H

#include<Macros.H>
#if (PHYSICS==COMPRESSIBLE)

AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
void Reconstruction2Face_MUSCL(amrex::Real& f_Face,
                               amrex::Real const& f_m,
                               amrex::Real const& f_c,
                               amrex::Real const& f_p,
                               int ID_Face)
{
    amrex::Real df_m = f_c - f_m;
    amrex::Real df_p = f_p - f_c;
    amrex::Real df;
    Limiter_Minmod(df,
                   df_m, df_p);
    f_Face = f_c + amrex::Real(ID_Face)*0.5*df;
}

#endif
#endif //COMPAS_RECONSTRUCTION2FACE_MUSCL_COMPRESSIBLENAVIERSTOKES_H