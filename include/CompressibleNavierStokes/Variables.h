#ifndef COMPAS_VARIABLES_H
#define COMPAS_VARIABLES_H

#include <Macros.H>
#include <Parm.H>
#include <Tools.H>

#if (PHYSICS == COMPRESSIBLENAVIERSTOKES)
inline constexpr int NSTATE = 2 + AMREX_SPACEDIM;
inline amrex::Vector<std::string> vnamesC = {"rho", AMREX_D_DECL("rho_u", "rho_v", "rho_w"), "rho_E"};
inline amrex::Vector<std::string> vnamesD = {"rho", AMREX_D_DECL(    "u",     "v",     "w"),     "P"};
enum StateIndex{
    INDEX_Mass      = 0,
    AMREX_D_DECL(
    INDEX_MomentumX = 1,
    INDEX_MomentumY = 2,
    INDEX_MomentumZ = 3),
    INDEX_Energy    = 1+AMREX_SPACEDIM
};

#endif
#endif //COMPAS_VARIABLES_H
