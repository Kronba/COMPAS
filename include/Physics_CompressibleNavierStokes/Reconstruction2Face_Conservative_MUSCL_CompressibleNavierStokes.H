// SPDX-License-Identifier: GPL-3.0-or-later WITH GPL-3.0-linking-exception
// Copyright (C) 2026 The Regents of the University of Michigan
// This file is part of COMPAS, free software under the GNU General Public License,
// version 3 or later, with an additional permission under section 7. It comes with
// ABSOLUTELY NO WARRANTY. See COPYRIGHT and LICENSE for details.

#ifndef COMPAS_RECONSTRUCTION2FACE_CONSERVATIVE_MUSCL_COMPRESSIBLENAVIERSTOKES_H
#define COMPAS_RECONSTRUCTION2FACE_CONSERVATIVE_MUSCL_COMPRESSIBLENAVIERSTOKES_H

#include<Macros.H>
#if (PHYSICS==COMPRESSIBLE)

AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
void Reconstruction2Face_Conservative_MUSCL(amrex::Array<amrex::Real,NSTATE>& Conservative_Face,
                                            amrex::Array<amrex::Real,NSTATE> const& Conservative_m,
                                            amrex::Array<amrex::Real,NSTATE> const& Conservative_c,
                                            amrex::Array<amrex::Real,NSTATE> const& Conservative_p,
                                            amrex::Real const& gamma,
                                            int ID_Face)
{
    amrex::Array<amrex::Real,NSTATE> Primitive_m;
    Conservative2Primitive(Primitive_m,
                           Conservative_m,
                           gamma);

    amrex::Array<amrex::Real,NSTATE> Primitive_c;
    Conservative2Primitive(Primitive_c,
                           Conservative_c,
                           gamma);

    amrex::Array<amrex::Real,NSTATE> Primitive_p;
    Conservative2Primitive(Primitive_p,
                           Conservative_p,
                           gamma);

    amrex::Array<amrex::Real,NSTATE> Primitive_Face;
    for (int iState = 0; iState < NSTATE; iState++)
    {
        amrex::Real f_m = Primitive_m[iState];
        amrex::Real f_c = Primitive_c[iState];
        amrex::Real f_p = Primitive_p[iState];
        amrex::Real f_Face;
        Reconstruction2Face_MUSCL(f_Face,
                                  f_m, f_c, f_p,
                                  ID_Face);
        Primitive_Face[iState] = f_Face;
    }

    Primitive2Conservative(Conservative_Face,
                           Primitive_Face,
                           gamma);
}

#endif
#endif //COMPAS_RECONSTRUCTION2FACE_CONSERVATIVE_MUSCL_COMPRESSIBLENAVIERSTOKES_H