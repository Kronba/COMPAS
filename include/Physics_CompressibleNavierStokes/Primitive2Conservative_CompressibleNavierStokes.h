#ifndef COMPAS_PRIMITIVE2CONSERVATIVE_COMPRESSIBLENAVIERSTOKES_H
#define COMPAS_PRIMITIVE2CONSERVATIVE_COMPRESSIBLENAVIERSTOKES_H

#include<Macros.H>
#if (PHYSICS==COMPRESSIBLE)

AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
void Primitive2Conservative(amrex::Array<amrex::Real,NSTATE>& Conservative,
                            amrex::Array<amrex::Real,NSTATE> const& Primitive,
                            amrex::Real const& gamma)
{
    amrex::rho;
    AMREX_D_DECL(amrex::Real u,
                 amrex::Real v,
                 amrex::Real w);
    amrex::Real p;
    Primitive2State(rho,
        AMREX_D_DECL(u, v, w),
                    p,
                    Primitive);
    AMREX_D_DECL(amrex::Real rho_u = rho*u,
                 amrex::Real rho_v = rho*v,
                 amrex::Real rho_w = rho*w);

    amrex::Real rho_e = 1.0/(gamma - 1.0)*p;

    amrex::Real rho_E = rho_e +(0.5)*rho*(AMREX_D_TERM(u*u,
                                                      +v*v,
                                                      +w*w));
    State2Conservative(Conservative,
                       rho,
        AMREX_D_DECL(rho_u, rho_v, rho_w),
                       rho_E);
}

#endif
#endif //COMPAS_PRIMITIVE2CONSERVATIVE_COMPRESSIBLENAVIERSTOKES_H