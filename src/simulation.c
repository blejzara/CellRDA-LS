/* SPDX-License-Identifier: MIT */
/*
 * Project:    CellRDA-LS
 * File:       simulation.c
 * Brief:      Top-level simulation control: initialization, time loop, finalization.
 *
 * Author:     Blaž Ivšić
 * Contact:    bivsic@irb.hr; 19blazz95@gmail.com
 * Copyright:  (c) 2023–2025 Blaž Ivšić
 *
 * License:    MIT — see LICENSE in the repository root.
 *
 * Notes:
 *   - Uses double precision; ensure consistency with I/O (NetCDF double).
 *   - Time integrator: explicit forward Euler (default); dt stability limits apply.
 *   - Grid: MAC staggered layout; see docs/NUMERICS.md.
 *   - Couplings: reaction–diffusion (membrane/cytosol) and shape/flow coupling.
 *
 * Version:    v1.0.0  |  Commit: <git short SHA>  |  Date: <YYYY-MM-DD>
 */


#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <netcdf.h>
#include <string.h>

#define ALLOC_ARRAY(name, type, rows, cols) \
    type *name = (type *)calloc((rows) * (cols), sizeof(type)); \
    if (name == NULL) \
    { \
        printf("Memory allocation failed for " #name "\n"); \
        exit(EXIT_FAILURE); \
    }

inline double Interpolate(double Frac_x, double Frac_y, double F_00, double F_10, double F_01, double F_11)
{
    // Function for interpolating value of function F at the fractional positions inside the computational cell.
    // Used for tracer particles.
    return (1-Frac_x)*(1-Frac_y)*F_00+Frac_x*(1-Frac_y)*F_10+(1-Frac_x)*Frac_y*F_01+Frac_x*Frac_y*F_11;
}
void Laplace_1(size_t I, size_t J, double dx, double dy, double *Lap, double *F)
{
    double InvDx2 = 1.0/(dx*dx);
    double InvDy2 = 1.0/(dy*dy);

    // Function for calculating Laplacian with standard CFD second derivative
    Lap[0]=(F[I-2]-2*F[0]+F[1])*InvDx2+(F[(J-2)*I]-2*F[0]+F[I])*InvDy2;
    for(size_t i=1; i<I-1; i++)
    {
        Lap[i]=(F[i-1]-2*F[i]+F[i+1])*InvDx2+(F[(J-2)*I+i]-2*F[i]+F[I+i])*InvDy2;
    }
    Lap[I-1]=Lap[0];
    for(size_t j=1; j<J-1; j++)
    {
        Lap[j*I]=(F[(j+1)*I-2]-2*F[j*I]+F[j*I+1])*InvDx2+(F[(j-1)*I]-2*F[j*I]+F[(j+1)*I])*InvDy2;
        for(size_t i=1; i<I-1; i++)
        {
            Lap[j*I+i]=(F[j*I+i-1]-2*F[j*I+i]+F[j*I+i+1])*InvDx2+(F[(j-1)*I+i]-2*F[j*I+i]+F[(j+1)*I+i])*InvDy2;
        }
        Lap[(j+1)*I-1]=Lap[j*I];
    }
    for(size_t i=0; i<I; i++)
    {
        Lap[(J-1)*I+i]=Lap[i];
    }
}

void Laplace_2(size_t I, size_t J, double dx, double dy, double *Lap, double *F)
{
    // Function for calculating Laplacian with double first derivative. (Most Precise)

    double Inv4Dx2 = 1.0/(4*dx*dx);
    double Inv4Dy2 = 1.0/(4*dy*dy);

    //First Row
    Lap[0]=(F[I-3]-2*F[0]+F[2])*Inv4Dx2+(F[(J-3)*I]-2*F[0]+F[2*I])*Inv4Dy2;
    Lap[1]=(F[I-2]-2*F[1]+F[3])*Inv4Dx2+(F[(J-3)*I+1]-2*F[1]+F[2*I+1])*Inv4Dy2;
    for(size_t i=2; i<I-2; i++)
    {
        Lap[i]=(F[i-2]-2*F[i]+F[i+2])*Inv4Dx2+(F[(J-3)*I+i]-2*F[i]+F[2*I+i])*Inv4Dy2;
    }
    Lap[I-2]=(F[I-4]-2*F[I-2]+F[1])*Inv4Dx2+(F[(J-2)*I-2]-2*F[I-2]+F[3*I-2])*Inv4Dy2;
    Lap[I-1]=Lap[0];
    //Second Row
    Lap[I]=(F[2*I-3]-2*F[I]+F[I+2])*Inv4Dx2+(F[(J-2)*I]-2*F[I]+F[3*I])*Inv4Dy2;
    Lap[I+1]=(F[2*I-2]-2*F[I+1]+F[I+3])*Inv4Dx2+(F[(J-2)*I+1]-2*F[I+1]+F[3*I+1])*Inv4Dy2;
    for(size_t i=2; i<I-2; i++)
    {
        Lap[I+i]=(F[I+i-2]-2*F[I+i]+F[I+i+2])*Inv4Dx2+(F[(J-2)*I+i]-2*F[I+i]+F[3*I+i])*Inv4Dy2;
    }
    Lap[2*I-2]=(F[2*I-4]-2*F[2*I-2]+F[I+1])*Inv4Dx2+(F[(J-1)*I-2]-2*F[2*I-2]+F[4*I-2])*Inv4Dy2;
    Lap[2*I-1]=Lap[I];
    // All inside
    for(size_t j=2; j<J-2; j++)
    {
        //First column
        Lap[j*I]=(F[(j+1)*I-3]-2*F[j*I]+F[j*I+2])*Inv4Dx2+(F[(j-2)*I]-2*F[j*I]+F[(j+2)*I])*Inv4Dy2;
        //Second column
        Lap[j*I+1]=(F[(j+1)*I-2]-2*F[j*I+1]+F[j*I+3])*Inv4Dx2+(F[(j-2)*I+1]-2*F[j*I+1]+F[(j+2)*I+1])*Inv4Dy2;
        // Middle
        for(size_t i=2; i<I-2; i++)
        {
            Lap[j*I+i]=(F[j*I+i-2]-2*F[j*I+i]+F[j*I+i+2])*Inv4Dx2+(F[(j-2)*I+i]-2*F[j*I+i]+F[(j+2)*I+i])*Inv4Dy2;
        }
        //Second to last column
        Lap[(j+1)*I-2]=(F[(j+1)*I-4]-2*F[(j+1)*I-2]+F[j*I+1])*Inv4Dx2+(F[(j-1)*I-2]-2*F[(j+1)*I-2]+F[(j+3)*I-2])*Inv4Dy2;
        //Last column
        Lap[(j+1)*I-1]=Lap[j*I];
    }
    //Second to last Row
    Lap[(J-2)*I]=(F[(J-1)*I-3]-2*F[(J-2)*I]+F[(J-2)*I+2])*Inv4Dx2+(F[(J-4)*I]-2*F[(J-2)*I]+F[I])*Inv4Dy2;
    Lap[(J-2)*I+1]=(F[(J-1)*I-2]-2*F[(J-2)*I+1]+F[(J-2)*I+3])*Inv4Dx2+(F[(J-4)*I+1]-2*F[(J-2)*I+1]+F[I+1])*Inv4Dy2;
    for(size_t i=2; i<I-2; i++)
    {
        Lap[(J-2)*I+i]=(F[(J-2)*I+i-2]-2*F[(J-2)*I+i]+F[(J-2)*I+i+2])*Inv4Dx2+(F[(J-4)*I+i]-2*F[(J-2)*I+i]+F[I+i])*Inv4Dy2;
    }
    Lap[(J-1)*I-2]=(F[(J-1)*I-4]-2*F[(J-1)*I-2]+F[(J-2)*I+1])*Inv4Dx2+(F[(J-3)*I-2]-2*F[(J-1)*I-2]+F[2*I-2])*Inv4Dy2;
    Lap[(J-1)*I-1]=Lap[(J-2)*I];
    // Last Row
    for(size_t i=0; i<I; i++)
    {
        Lap[(J-1)*I+i]=Lap[i];
    }
}
void Laplace_3(size_t I, size_t J, double dx, double dy, double *Lap, double *F)
{
    // Function for calculating Laplacian with 9-point stencil.
    // Constant gamma can be changed so that we get different representations. "https://en.wikipedia.org/wiki/Nine-point_stencil"
    // gamma=1/3 gives the rotationally invariant Laplacian. Also called "Patra-Karttunen" or "Mehrstellen".
    // gamma=1/2 gives optimally isotropic Laplacian. Also called "Oono-Puri".
    double gamma=1/2;
    double pD=0.5*gamma/(dx*dy);
    double pCA=(1-gamma)/(dx*dy);
    double pC=(-4+2*gamma)/(dx*dy);

    Lap[0]=pD*F[2*I-2]+pCA*F[I]+pD*F[I+1]+pCA*F[I-2]+pC*F[0]+pCA*F[1]+pD*F[(J-1)*I-2]+pCA*F[(J-2)*I]+pD*F[(J-2)*I+1];
    for(size_t i=1; i<I-1; i++)
    {
        Lap[i]=pD*F[I+i-1]+pCA*F[I+i]+pD*F[I+i+1]+pCA*F[i-1]+pC*F[i]+pCA*F[i+1]+pD*F[(J-2)*I+i-1]+pCA*F[(J-2)*I+i]+pD*F[(J-2)*I+i+1];
    }
    Lap[I-1]=Lap[0];
    for(size_t j=1; j<J-1; j++)
    {
        Lap[j*I]=pD*F[(j+2)*I-2]+pCA*F[(j+1)*I]+pD*F[(j+1)*I+1]+pCA*F[(j+1)*I-2]+pC*F[j*I]+pCA*F[j*I+1]+pD*F[j*I-2]+pCA*F[(j-1)*I]+pD*F[(j-1)*I+1];
        for(size_t i=1; i<I-1; i++)
        {
            Lap[j*I+i]=pD*F[(j+1)*I+i-1]+pCA*F[(j+1)*I+i]+pD*F[(j+1)*I+i+1]+pCA*F[j*I+i-1]+pC*F[j*I+i]+pCA*F[j*I+i+1]+pD*F[(j-1)*I+i-1]+pCA*F[(j-1)*I+i]+pD*F[(j-1)*I+i+1];
        }
        Lap[(j+1)*I-1]=Lap[j*I];
    }
    for(size_t i=0; i<I; i++)
    {
        Lap[(J-1)*I+i]=Lap[i];
    }
}

static inline void	LSGrad(size_t I, size_t J, double dx, double dy, double CO,
                          const double *restrict Phi,
                          double *restrict gPhi, double *restrict gXPhi, double *restrict gYPhi)
{
    const double inv2dx = 1.0 / (2.0*dx);
    const double inv2dy = 1.0 / (2.0*dy);

    gXPhi[0]=(Phi[1]-Phi[I-2])*inv2dx;
    gYPhi[0]=(Phi[I]-Phi[(J-2)*I])*inv2dy;
    for(size_t i=1; i<I-1; i++)
    {
        gXPhi[i]=(Phi[i+1]-Phi[i-1])*inv2dx;
        gYPhi[i]=(Phi[I+i]-Phi[(J-2)*I+i])*inv2dy;
    }
    for(size_t j=1; j<J-1; j++)
    {
        gXPhi[j*I]=(Phi[j*I+1]-Phi[(j+1)*I-2])*inv2dx;
        gYPhi[j*I]=(Phi[(j+1)*I]-Phi[(j-1)*I])*inv2dy;
        for(size_t i=1; i<I-1; i++)
        {
            size_t idx = j*I + i;
            gXPhi[idx]=(Phi[idx+1]-Phi[idx-1])*inv2dx;
            gYPhi[idx]=(Phi[idx+I]-Phi[idx-I])*inv2dy;
        }
    }

    for(size_t j=0; j<J-1; j++)
    {
        const size_t base = j*I;
        gXPhi[base + I-1] = gXPhi[base];
        gYPhi[base + I-1] = gYPhi[base];
    }
    for(size_t i=0; i<I; i++)
    {
        gXPhi[(J-1)*I+i]=gXPhi[i];
        gYPhi[(J-1)*I+i]=gYPhi[i];
    }
    for(size_t j=0; j<J; j++)
    {
        for(size_t i=0; i<I; i++)
        {
            const size_t idx = j*I + i;
            gPhi[idx] = sqrt(gXPhi[idx]*gXPhi[idx] + gYPhi[idx]*gYPhi[idx]);
        }
    }
}

void LSGrad_2(size_t I, size_t J, double dx, double dy, double CO,
                          const double *restrict Phi,
                          double *restrict gPhi, double *restrict gXPhi, double *restrict gYPhi)
{
    // Function for calculating gradient with second order finite difference
    const double Cm2x = 1/(12*dx);
    const double Cm1x = -2/(3*dx);
    const double Cp1x = 2/(3*dx);
    const double Cp2x = -1/(12*dx);
    const double Cm2y = 1/(12*dy);
    const double Cm1y = -2/(3*dy);
    const double Cp1y = 2/(3*dy);
    const double Cp2y = -1/(12*dy);

    //First Row
    // X
    gXPhi[0] = Cm2x*Phi[I-3] + Cm1x*Phi[I-2] + Cp1x*Phi[1] + Cp2x*Phi[2];
    gXPhi[1] = Cm2x*Phi[I-2] + Cm1x*Phi[0] + Cp1x*Phi[2] + Cp2x*Phi[3];
    // Y
    gYPhi[0] = Cm2y*Phi[(J-3)*I] + Cm1y*Phi[(J-2)*I] + Cp1y*Phi[I] + Cp2y*Phi[2*I];
    gYPhi[1] = Cm2y*Phi[(J-3)*I+1] + Cm1y*Phi[(J-2)*I+1] + Cp1y*Phi[I+1] + Cp2y*Phi[2*I+1];
    for(size_t i=2; i<I-2; i++)
    {
        // X
        gXPhi[i] = Cm2x*Phi[i-2] + Cm1x*Phi[i-1] + Cp1x*Phi[i+1] + Cp2x*Phi[i+2];
        // Y
        gYPhi[i] = Cm2y*Phi[(J-3)*I+i] + Cm1y*Phi[(J-2)*I+i] + Cp1y*Phi[I+i] + Cp2y*Phi[2*I+i];
    }
    // X
    gXPhi[I-2] = Cm2x*Phi[I-4] + Cm1x*Phi[I-3] + Cp1x*Phi[0] + Cp2x*Phi[1];
    gXPhi[I-1] = gXPhi[0];
    // Y
    gYPhi[I-2] = Cm2y*Phi[(J-2)*I-2] + Cm1y*Phi[(J-1)*I-2] + Cp1y*Phi[2*I-2] + Cp2y*Phi[3*I-2];
    gYPhi[I-1] = gYPhi[0];
    //Second Row
    // X
    gXPhi[I] = Cm2x*Phi[2*I-3] + Cm1x*Phi[2*I-2] + Cp1x*Phi[I+1] + Cp2x*Phi[I+2];
    gXPhi[I+1] = Cm2x*Phi[2*I-2] + Cm1x*Phi[I] + Cp1x*Phi[I+2] + Cp2x*Phi[I+3];
    // Y
    gYPhi[I] = Cm2y*Phi[(J-2)*I] + Cm1y*Phi[0] + Cp1y*Phi[2*I] + Cp2y*Phi[3*I];
    gYPhi[I+1] = Cm2y*Phi[(J-2)*I+1] + Cm1y*Phi[1] + Cp1y*Phi[2*I+1] + Cp2y*Phi[3*I+1];
    for(size_t i=2; i<I-2; i++)
    {
        // X
        gXPhi[I+i] = Cm2x*Phi[I+i-2] + Cm1x*Phi[I+i-1] + Cp1x*Phi[I+i+1] + Cp2x*Phi[I+i+2];
        // Y
        gYPhi[I+i] = Cm2y*Phi[(J-2)*I+i] + Cm1y*Phi[i] + Cp1y*Phi[2*I+i] + Cp2y*Phi[3*I+i];
    }
    // X
    gXPhi[2*I-2] = Cm2x*Phi[2*I-4] + Cm1x*Phi[2*I-3] + Cp1x*Phi[I] + Cp2x*Phi[I+1];
    gXPhi[2*I-1] = gXPhi[I];
    // Y
    gYPhi[2*I-2] = Cm2y*Phi[(J-1)*I-2] + Cm1y*Phi[I-2] + Cp1y*Phi[3*I-2] + Cp2y*Phi[4*I-2];
    gYPhi[2*I-1] = gYPhi[I];
    // All inside
    for(size_t j=2; j<J-2; j++)
    {
        // First column
        // X
        gXPhi[j*I] = Cm2x*Phi[(j+1)*I-3] + Cm1x*Phi[(j+1)*I-2] + Cp1x*Phi[j*I+1] + Cp2x*Phi[j*I+2];
        // Y
        gYPhi[j*I] = Cm2y*Phi[(j-2)*I] + Cm1y*Phi[(j-1)*I] + Cp1y*Phi[(j+1)*I] + Cp2y*Phi[(j+2)*I];
        // Second column
        // X
        gXPhi[j*I+1] = Cm2x*Phi[(j+1)*I-2] + Cm1x*Phi[j*I] + Cp1x*Phi[j*I+2] + Cp2x*Phi[j*I+3];
        // Y
        gYPhi[j*I+1] = Cm2y*Phi[(j-2)*I+1] + Cm1y*Phi[(j-1)*I+1] + Cp1y*Phi[(j+1)*I+1] + Cp2y*Phi[(j+2)*I+1];

        // Middle
        for(size_t i=2; i<I-2; i++)
        {
            // X
            gXPhi[j*I+i] = Cm2x*Phi[j*I+i-2] + Cm1x*Phi[j*I+i-1] + Cp1x*Phi[j*I+i+1] + Cp2x*Phi[j*I+i+2];
            // Y
            gYPhi[j*I+i] = Cm2y*Phi[(j-2)*I+i] + Cm1y*Phi[(j-1)*I+i] + Cp1y*Phi[(j+1)*I+i] + Cp2y*Phi[(j+2)*I+i];
        }
        // Second to last column
        // X
        gXPhi[(j+1)*I-2] = Cm2x*Phi[(j+1)*I-4] + Cm1x*Phi[(j+1)*I-3] + Cp1x*Phi[j*I] + Cp2x*Phi[j*I+1];
        // Y
        gYPhi[(j+1)*I-2] = Cm2y*Phi[(j-1)*I-2] + Cm1y*Phi[j*I-2] + Cp1y*Phi[(j+2)*I-2] + Cp2y*Phi[(j+3)*I-2];
        // Last column
        // X
        gXPhi[(j+1)*I-1] = gXPhi[j*I];
        // Y
        gYPhi[(j+1)*I-1] = gYPhi[j*I];
    }
    // Second to last Row
    // X
    gXPhi[(J-2)*I] = Cm2x*Phi[(J-1)*I-3] + Cm1x*Phi[(J-1)*I-2] + Cp1x*Phi[(J-2)*I+1] + Cp2x*Phi[(J-2)*I+2];
    gXPhi[(J-2)*I+1] = Cm2x*Phi[(J-1)*I-2] + Cm1x*Phi[(J-2)*I] + Cp1x*Phi[(J-2)*I+2] + Cp2x*Phi[(J-2)*I+3];
    // Y
    gYPhi[(J-2)*I] = Cm2y*Phi[(J-4)*I] + Cm1y*Phi[(J-3)*I] + Cp1y*Phi[0] + Cp2y*Phi[I];
    gYPhi[(J-2)*I+1] = Cm2y*Phi[(J-4)*I+1] + Cm1y*Phi[(J-3)*I+1] + Cp1y*Phi[1] + Cp2y*Phi[I+1];
    for(size_t i=2; i<I-2; i++)
    {
        // X
        gXPhi[(J-2)*I+i] = Cm2x*Phi[(J-2)*I+i-2] + Cm1x*Phi[(J-2)*I+i-1] + Cp1x*Phi[(J-2)*I+i+1] + Cp2x*Phi[(J-2)*I+i+2];
        // Y
        gYPhi[(J-2)*I+i] = Cm2y*Phi[(J-4)*I+i] + Cm1y*Phi[(J-3)*I+i] + Cp1y*Phi[i] + Cp2y*Phi[I+i];
    }
    // X
    gXPhi[(J-1)*I-2] = Cm2x*Phi[(J-1)*I-4] + Cm1x*Phi[(J-1)*I-3] + Cp1x*Phi[(J-2)*I] + Cp2x*Phi[(J-2)*I+1];
    gXPhi[(J-1)*I-1] = gXPhi[(J-2)*I];
    // Y
    gYPhi[(J-1)*I-2] = Cm2y*Phi[(J-3)*I-2] + Cm1y*Phi[(J-2)*I-2] + Cp1y*Phi[I-2] + Cp2y*Phi[2*I-2];
    gYPhi[(J-1)*I-1] = gYPhi[(J-2)*I];

    // Last Row
    // X, Y
    for(size_t i=0; i<I; i++)
    {
        gXPhi[(J-1)*I+i]=gXPhi[i];
        gYPhi[(J-1)*I+i]=gYPhi[i];
    }
}

double PrepStep(size_t I, size_t J, double dx, double dy, double dt, double eps, double nu, double CO, double vBB, double vBS, int MaxIter, double PTol, int *nIterStep, double Si0, double kSi, double kC, double Beta, double Rmax, double Alpha, double Area0, double NuOut, double RNu,
                double *Vx, double *Vy, double *Phi, double *C_RT, double *C_RD, double *C_G, double *C_Gc, double *P,
                double *gPhi, double *gXPhi, double *gYPhi, double *nX, double *nY, double *VnsX, double *VnsY, double *Div, double *Fx, double *Fy, double *K, double *UB, double *US, double *FxB, double *FyB, double *FxS, double *FyS, double *gXC_RT, double *gYC_RT, double *gXC_RD, double *gYC_RD, double *gXC_G, double *gYC_G, double *gXC_Gc, double *gYC_Gc, double *LapPhi, double *LapUS, double *LapUB, double *LapC_RD, double *LapC_G, double *LapC_RT, double *LapC_Gc, double *RMaxRat, double *gXNu, double *gYNu)
{
    // This function prepares all needed matrices/vectors for computation of a single step.
    // First group arguments of this function (I, J, dx, dy, dt, eps, nu, CO, vBB, vBS, MaxIter, PTol, nIterStep, Si0, kSi, kC, Beta, Rmax,...) are parameters of the simulation.
    // Second group arguments of this function (Vx, Vy, Phi, C_RT, C_RD, C_G, C_Gc, P) are matrices supplied from the previous step
    // Third group of arguments of this function (P, gPhi, gXPhi, gYPhi, nX, nY, VnsX, VnsY, Div, Fx, Fy, K, UB, US, FxB, FyB, FxS, FyS, gXC_RT, gYC_RT, gXC_RD, gYC_RD, gXC_G, gYC_G, gXC_Gc, gYC_Gc, LapPhi, LapUS, LapUB, LapC_RD, LapC_G, LapC_RT, LapC_Gc, RMaxRat) are matrices that will be computed in this function.

    //Variables for measuring time taken execution of this function.
    double TimeSpent;
    clock_t TimeStart;
    clock_t TimeEnd;

    TimeStart = clock();

    // Helper variables
    double InvDx = 1.0/dx;
    double InvDy = 1.0/dy;
    double Inv2Dx = 1.0/(2.0*dx);
    double Inv2Dy = 1.0/(2.0*dy);
    double InvDx2 = 1.0/(dx*dx);
    double InvDy2 = 1.0/(dy*dy);

    double LSThresh = 1e-3;
    int LSMaxIter = 20;
    double Eps = eps/6.0;
    double Tau = 0.5 *  (dx < dy ? dx : dy);

    // LSReinitialization
    int Converged = 0, LSIter = 0;
    while(LSIter < LSMaxIter)
    {
        LSGrad(I,J,dx,dy,CO,Phi,gPhi,gXPhi,gYPhi);
        Converged = 1;
        for(size_t j=0;j<J-1 && Converged;j++)
        {
            for(size_t i=0;i<I-1;i++)
            {
                double err = fabs(gPhi[j*I+i] * Eps - Phi[j*I+i]*(1.0-Phi[j*I+i]));
                if(err > LSThresh)
                {
                    Converged = 0;
                    break;
                }
            }
        }
        if(!Converged)
        {
            for (size_t j = 0; j < J-1; ++j)
            {
                for (size_t i = 0; i < I-1; ++i)
                {
                    size_t idx  = j*I + i;
                    double phi  = Phi[idx];
                    double grad = gPhi[idx];
                    double rhs  = (1.0 - 2.0*phi) * (grad * Eps - phi*(1.0 - phi));
                    Phi[idx] = phi + Tau * rhs;
                }
            }
            for(size_t j=0; j<J-1; j++)
            {
                Phi[(j+1)*I - 1] = Phi[j*I];
            }
            for(size_t i=0; i<I; i++)
            {
                Phi[(J-1)*I + i] = Phi[i];
            }
            LSIter++;
        }
        else
        {
            goto LSReintiFinished;
        }
    }
    LSGrad(I,J,dx,dy,CO,Phi,gPhi,gXPhi,gYPhi);
    LSReintiFinished:

    // Calculation of Divergence of the velocity.
    // Must be computed separately because of the staggered grid.
    for(size_t j=0; j<J-1; j++)
    {
        Div[j*I]=(Vx[j*(I-1)]-Vx[(j+1)*(I-1)-1])*InvDx;
        for(size_t i=1; i<I-1; i++)
        {
            Div[j*I+i]=(Vx[j*(I-1)+i]-Vx[j*(I-1)+i-1])*InvDx;
        }
        Div[(j+1)*I-1]=Div[j*I];
    }
    for(size_t i=0; i<I; i++)
    {
        Div[(J-1)*I+i]=Div[i];
    }
    //Vy divergence
    for(size_t i=0; i<I-1; i++)
    {
        Div[i]=Div[i]+(Vy[i]-Vy[(J-2)*I+i])*InvDy;
        for(size_t j=1; j<J-1; j++)
        {
            Div[j*I+i]=Div[j*I+i]+(Vy[j*I+i]-Vy[(j-1)*I+i])*InvDy;
        }
        Div[(J-1)*I+i]=Div[i];
    }
    for(size_t j=0; j<J; j++)
    {
        Div[(j+1)*I-1]=Div[j*I];
    }

    // Computation of non-Staggered velocity, Phi Gradient, C_RT, C_RD, C_Gc and C_G Gradient

    // non-Staggered velocity Vx
    VnsX[0]=(Vx[0]+Vx[I-2])*0.5;
    for(size_t i=1; i<I-1; i++)
    {
        VnsX[i]=(Vx[i]+Vx[i-1])*0.5;
    }
    VnsX[I-1]=VnsX[0];
    for(size_t j=1; j<J-1; j++)
    {
        VnsX[j*I]=(Vx[j*(I-1)]+Vx[(j+1)*(I-1)-1])*0.5;
        for(size_t i=1; i<I-1; i++)
        {
            VnsX[j*I+i]=(Vx[j*(I-1)+i]+Vx[j*(I-1)+i-1])*0.5;
        }
        VnsX[(j+1)*I-1]=VnsX[j*I];
    }
    for(size_t i=0; i<I; i++)
    {
        VnsX[(J-1)*I+i]=VnsX[i];
    }

    // non-Staggered velocity Vy
    VnsY[0]=(Vy[0]+Vy[(J-2)*I])*0.5;
    for(size_t i=1; i<I-1; i++)
    {
        VnsY[i]=(Vy[i]+Vy[(J-2)*I+i])*0.5;
    }
    VnsY[I-1]=VnsY[0];
    for(size_t j=1; j<J-1; j++)
    {
        VnsY[j*I]=(Vy[j*I]+Vy[(j-1)*I])*0.5;
        for(size_t i=1; i<I-1; i++)
        {
            VnsY[j*I+i]=(Vy[j*I+i]+Vy[(j-1)*I+i])*0.5;
        }
        VnsY[(j+1)*I-1]=VnsY[j*I];
    }
    for(size_t i=0; i<I; i++)
    {
        VnsY[(J-1)*I+i]=VnsY[i];
    }

    // C_RT Gradient
    gXC_RT[0]=(C_RT[1]-C_RT[I-2])*Inv2Dx;
    gYC_RT[0]=(C_RT[I]-C_RT[(J-2)*I])*Inv2Dy;
    for(size_t i=1; i<I-1; i++)
    {
        gXC_RT[i]=(C_RT[i+1]-C_RT[i-1])*Inv2Dx;
        gYC_RT[i]=(C_RT[I+i]-C_RT[(J-2)*I+i])*Inv2Dy;
    }
    gXC_RT[I-1]=gXC_RT[0];
    gYC_RT[I-1]=gYC_RT[0];
    for(size_t j=1; j<J-1; j++)
    {
        gXC_RT[j*I]=(C_RT[j*I+1]-C_RT[(j+1)*I-2])*Inv2Dx;
        gYC_RT[j*I]=(C_RT[(j+1)*I]-C_RT[(j-1)*I])*Inv2Dy;
        for(size_t i=1; i<I-1; i++)
        {
            gXC_RT[j*I+i]=(C_RT[j*I+i+1]-C_RT[j*I+i-1])*Inv2Dx;
            gYC_RT[j*I+i]=(C_RT[(j+1)*I+i]-C_RT[(j-1)*I+i])*Inv2Dy;
        }
        gXC_RT[(j+1)*I-1]=gXC_RT[j*I];
        gYC_RT[(j+1)*I-1]=gYC_RT[j*I];
    }
    for(size_t i=0; i<I; i++)
    {
        gXC_RT[(J-1)*I+i]=gXC_RT[i];
        gYC_RT[(J-1)*I+i]=gYC_RT[i];
    }

    // C_RD Gradient
    gXC_RD[0]=(C_RD[1]-C_RD[I-2])*Inv2Dx;
    gYC_RD[0]=(C_RD[I]-C_RD[(J-2)*I])*Inv2Dy;
    for(size_t i=1; i<I-1; i++)
    {
        gXC_RD[i]=(C_RD[i+1]-C_RD[i-1])*Inv2Dx;
        gYC_RD[i]=(C_RD[I+i]-C_RD[(J-2)*I+i])*Inv2Dy;
    }
    gXC_RD[I-1]=gXC_RD[0];
    gYC_RD[I-1]=gYC_RD[0];
    for(size_t j=1; j<J-1; j++)
    {
        gXC_RD[j*I]=(C_RD[j*I+1]-C_RD[(j+1)*I-2])*Inv2Dx;
        gYC_RD[j*I]=(C_RD[(j+1)*I]-C_RD[(j-1)*I])*Inv2Dy;
        for(size_t i=1; i<I-1; i++)
        {
            gXC_RD[j*I+i]=(C_RD[j*I+i+1]-C_RD[j*I+i-1])*Inv2Dx;
            gYC_RD[j*I+i]=(C_RD[(j+1)*I+i]-C_RD[(j-1)*I+i])*Inv2Dy;
        }
        gXC_RD[(j+1)*I-1]=gXC_RD[j*I];
        gYC_RD[(j+1)*I-1]=gYC_RD[j*I];
    }
    for(size_t i=0; i<I; i++)
    {
        gXC_RD[(J-1)*I+i]=gXC_RD[i];
        gYC_RD[(J-1)*I+i]=gYC_RD[i];
    }

    // C_G Gradient
    gXC_G[0]=(C_G[1]-C_G[I-2])*Inv2Dx;
    gYC_G[0]=(C_G[I]-C_G[(J-2)*I])*Inv2Dy;
    for(size_t i=1; i<I-1; i++)
    {
        gXC_G[i]=(C_G[i+1]-C_G[i-1])*Inv2Dx;
        gYC_G[i]=(C_G[I+i]-C_G[(J-2)*I+i])*Inv2Dy;
    }
    gXC_G[I-1]=gXC_G[0];
    gYC_G[I-1]=gYC_G[0];
    for(size_t j=1; j<J-1; j++)
    {
        gXC_G[j*I]=(C_G[j*I+1]-C_G[(j+1)*I-2])*Inv2Dx;
        gYC_G[j*I]=(C_G[(j+1)*I]-C_G[(j-1)*I])*Inv2Dy;
        for(size_t i=1; i<I-1; i++)
        {
            gXC_G[j*I+i]=(C_G[j*I+i+1]-C_G[j*I+i-1])*Inv2Dx;
            gYC_G[j*I+i]=(C_G[(j+1)*I+i]-C_G[(j-1)*I+i])*Inv2Dy;
        }
        gXC_G[(j+1)*I-1]=gXC_G[j*I];
        gYC_G[(j+1)*I-1]=gYC_G[j*I];
    }
    for(size_t i=0; i<I; i++)
    {
        gXC_G[(J-1)*I+i]=gXC_G[i];
        gYC_G[(J-1)*I+i]=gYC_G[i];
    }

    // C_Gc Gradient
    gXC_Gc[0]=(C_Gc[1]-C_Gc[I-2])*Inv2Dx;
    gYC_Gc[0]=(C_Gc[I]-C_Gc[(J-2)*I])*Inv2Dy;
    for(size_t i=1; i<I-1; i++)
    {
        gXC_Gc[i]=(C_Gc[i+1]-C_Gc[i-1])*Inv2Dx;
        gYC_Gc[i]=(C_Gc[I+i]-C_Gc[(J-2)*I+i])*Inv2Dy;
    }
    gXC_Gc[I-1]=gXC_Gc[0];
    gYC_Gc[I-1]=gYC_Gc[0];
    for(size_t j=1; j<J-1; j++)
    {
        gXC_Gc[j*I]=(C_Gc[j*I+1]-C_Gc[(j+1)*I-2])*Inv2Dx;
        gYC_Gc[j*I]=(C_Gc[(j+1)*I]-C_Gc[(j-1)*I])*Inv2Dy;
        for(size_t i=1; i<I-1; i++)
        {
            gXC_Gc[j*I+i]=(C_Gc[j*I+i+1]-C_Gc[j*I+i-1])*Inv2Dx;
            gYC_Gc[j*I+i]=(C_Gc[(j+1)*I+i]-C_Gc[(j-1)*I+i])*Inv2Dy;
        }
        gXC_Gc[(j+1)*I-1]=gXC_Gc[j*I];
        gYC_Gc[(j+1)*I-1]=gYC_Gc[j*I];
    }
    for(size_t i=0; i<I; i++)
    {
        gXC_Gc[(J-1)*I+i]=gXC_Gc[i];
        gYC_Gc[(J-1)*I+i]=gYC_Gc[i];
    }

    double GMaxInv = 2*eps/3;

    for(size_t j=0; j<J; j++)
    {
        for(size_t i=0; i<I; i++)
        {
            nX[j*I+i]=gXPhi[j*I+i]/gPhi[j*I+i];
            nY[j*I+i]=gYPhi[j*I+i]/gPhi[j*I+i];
        }
    }

    // Calculating Curvature
    K[0]=(nX[1]-nX[I-2])*Inv2Dx+(nY[I]-nY[(J-2)*I])*Inv2Dy;
    for(size_t i=1; i<I-1; i++)
    {
        K[i]=(nX[i+1]-nX[i-1])*Inv2Dx+(nY[I+i]-nY[(J-2)*I+i])*Inv2Dy;
    }
    K[I-1]=K[0];
    for(size_t j=1; j<J-1; j++)
    {
        // First Cell All Rows
        K[j*I]=(nX[j*I+1]-nX[(j+1)*I-2])*Inv2Dx+(nY[(j+1)*I]-nY[(j-1)*I])*Inv2Dy;
        // All Inside
        for(size_t i=1; i<I-1; i++)
        {
            K[j*I+i]=(nX[j*I+i+1]-nX[j*I+i-1])*Inv2Dx+(nY[(j+1)*I+i]-nY[(j-1)*I+i])*Inv2Dy;
        }
        // Last Cell All Rows
        K[(j+1)*I-1]=K[j*I];
    }
    // Last Row
    for(size_t i=0; i<I; i++)
    {
        K[(J-1)*I+i]=K[i];
    }

    for(size_t j=0; j<J; j++)
    {
        for(size_t i=0; i<I; i++)
        {
            if(gPhi[j*I+i]<CO)
            {
                US[j*I+i]=vBS;
                RMaxRat[j*I+i]=0;
                K[j*I+i]=0;
                nX[j*I+i]=0;
                nY[j*I+i]=0;
                gPhi[j*I+i]=0;
                gXPhi[j*I+i]=0;
                gYPhi[j*I+i]=0;
            }
            else
            {
                US[j*I+i]=-log(gPhi[j*I+i]*(2*eps/3)); //We don't need normalization the gradient of potential should not change.
                RMaxRat[j*I+i]=C_RT[j*I+i]/(Rmax*gPhi[j*I+i]*GMaxInv);
            }
            if(Phi[j*I+i]<CO)
            {
                UB[j*I+i]=vBB;
            }
            else
            {
                UB[j*I+i]=-log(Phi[j*I+i]);
            }
        }
    }

    // Computing Force from the Potentials UB and US
    // Force (no minus sign because it was factored out beforehand)

    // Bulk X
    FxB[0]=(UB[1]-UB[I-2])*Inv2Dx;
    for(size_t i=1; i<I-1; i++)
    {
        FxB[i]=(UB[i+1]-UB[i-1])*Inv2Dx;
    }
    FxB[I-1]=FxB[0];
    for(size_t j=1; j<J-1; j++)
    {
        FxB[j*I]=(UB[j*I+1]-UB[(j+1)*I-2])*Inv2Dx;
        for(size_t i=1; i<I-1; i++)
        {
            FxB[j*I+i]=(UB[j*I+i+1]-UB[j*I+i-1])*Inv2Dx;
        }
        FxB[(j+1)*I-1]=FxB[j*I];
    }
    for(size_t i=0; i<I; i++)
    {
        FxB[(J-1)*I+i]=FxB[i];
    }

     // Bulk Y
    FyB[0]=(UB[I]-UB[(J-2)*I])*Inv2Dy;
    for(size_t i=1; i<I-1; i++)
    {
        FyB[i]=(UB[I+i]-UB[(J-2)*I+i])*Inv2Dy;
    }
    FyB[I-1]=FyB[0];
    for(size_t j=1; j<J-1; j++)
    {
        FyB[j*I]=(UB[(j+1)*I]-UB[(j-1)*I])*Inv2Dy;
        for(size_t i=1; i<I-1; i++)
        {
            FyB[j*I+i]=(UB[(j+1)*I+i]-UB[(j-1)*I+i])*Inv2Dy;
        }
        FyB[(j+1)*I-1]=FyB[j*I];
    }
    for(size_t i=0; i<I; i++)
    {
        FyB[(J-1)*I+i]=FyB[i];
    }

    // Surface X
    FxS[0]=(US[1]-US[I-2])*Inv2Dx;
    for(size_t i=1; i<I-1; i++)
    {
        FxS[i]=(US[i+1]-US[i-1])*Inv2Dx;
    }
    FxS[I-1]=FxS[0];
    for(size_t j=1; j<J-1; j++)
    {
        FxS[j*I]=(US[j*I+1]-US[(j+1)*I-2])*Inv2Dx;
        for(size_t i=1; i<I-1; i++)
        {
            FxS[j*I+i]=(US[j*I+i+1]-US[j*I+i-1])*Inv2Dx;
        }
        FxS[(j+1)*I-1]=FxS[j*I];
    }
    for(size_t i=0; i<I; i++)
    {
        FxS[(J-1)*I+i]=FxS[i];
    }

    // Surface Y
    FyS[0]=(US[I]-US[(J-2)*I])*Inv2Dy;
    for(size_t i=1; i<I-1; i++)
    {
        FyS[i]=(US[I+i]-US[(J-2)*I+i])*Inv2Dy;
    }
    FyS[I-1]=FyS[0];
    for(size_t j=1; j<J-1; j++)
    {
        FyS[j*I]=(US[(j+1)*I]-US[(j-1)*I])*Inv2Dy;
        for(size_t i=1; i<I-1; i++)
        {
            FyS[j*I+i]=(US[(j+1)*I+i]-US[(j-1)*I+i])*Inv2Dy;
        }
        FyS[(j+1)*I-1]=FyS[j*I];
    }
    for(size_t i=0; i<I; i++)
    {
        FyS[(J-1)*I+i]=FyS[i];
    }

    // Computing Area of the cell
    double Area=0;
    for(size_t j=0;j<J-1;j++)
    {
        for(size_t i=0;i<I-1;i++)
        {
            Area=Area+Phi[j*I+i];
        }
    }
// Computing Force on the Fluid
    for(size_t j=0;j<J;j++)
    {
        for(size_t i=0;i<I;i++)
        {
            Fx[j*I+i]=((Si0+kSi*C_RT[j*I+i])*K[j*I+i]*(-nX[j*I+i])+kSi*gXC_RT[j*I+i]-kSi*(-nX[j*I+i]*gXC_RT[j*I+i]-nY[j*I+i]*gYC_RT[j*I+i])*(-nX[j*I+i])-kC*C_RT[j*I+i]*nX[j*I+i])*gPhi[j*I+i]-Beta*VnsX[j*I+i]+Alpha*(Area-Area0)*(-nX[j*I+i]);
            Fy[j*I+i]=((Si0+kSi*C_RT[j*I+i])*K[j*I+i]*(-nY[j*I+i])+kSi*gYC_RT[j*I+i]-kSi*(-nX[j*I+i]*gXC_RT[j*I+i]-nY[j*I+i]*gYC_RT[j*I+i])*(-nY[j*I+i])-kC*C_RT[j*I+i]*nY[j*I+i])*gPhi[j*I+i]-Beta*VnsY[j*I+i]+Alpha*(Area-Area0)*(-nY[j*I+i]);
        }
    }

    // Computing Laplacian
//    Laplace_3(I,J,dx,dy,LapPhi,Phi); // Using 9-point stencil
    Laplace_2(I,J,dx,dy,LapUB,UB);  // Using Double fist derivative for precision
    Laplace_2(I,J,dx,dy,LapUS,US); // Using Double fist derivative for precision
    Laplace_3(I,J,dx,dy,LapC_RD,C_RD); // Using 9-point stencil
    Laplace_3(I,J,dx,dy,LapC_RT,C_RT); // Using 9-point stencil
    Laplace_3(I,J,dx,dy,LapC_G,C_G); // Using 9-point stencil
    Laplace_3(I,J,dx,dy,LapC_Gc,C_Gc); // Using 9-point stencil


    // Computing Pressure
    double S_RHS=0; // This is sum of differences in RHS of Laplacian and computed Laplacian
    int nIter=0; // Iteration cycle
    double Diff_RHS=1; // Setting high initial value of the difference
    ALLOC_ARRAY(RHS,double,I,J); ALLOC_ARRAY(Diff_M,double,I,J);
    //Right hand side of Laplacian for Pressure
    //First row
    RHS[0]=-dx*dy*((Fx[1]-Fx[I-2])*Inv2Dx+(Fy[I]-Fy[(J-2)*I])*Inv2Dy+Div[0]/dt+nu*((Div[I-2]-2*Div[0]+Div[1])*InvDx2+(Div[(J-2)*I]-2*Div[0]+Div[I])*InvDy2))*0.25;
    for(size_t i=1; i<I-1; i++)
    {
        RHS[i]=-dx*dy*((Fx[i+1]-Fx[i-1])*Inv2Dx+(Fy[I+i]-Fy[(J-2)*I+i])*Inv2Dy+Div[i]/dt+nu*((Div[i-1]-2*Div[i]+Div[i+1])*InvDx2+(Div[(J-2)*I+i]-2*Div[i]+Div[I+i])*InvDy2))*0.25;
    }
    RHS[I-1]=RHS[0];
    //All inside
    for(size_t j=1; j<J-1; j++)
    {
        RHS[j*I]=-dx*dy*((Fx[j*I+1]-Fx[(j+1)*I-2])*Inv2Dx+(Fy[(j+1)*I]-Fy[(j-1)*I])*Inv2Dy+Div[j*I]/dt+nu*((Div[(j+1)*I-2]-2*Div[j*I]+Div[j*I+1])*InvDx2+(Div[(j-1)*I]-2*Div[j*I]+Div[(j+1)*I])*InvDy2))*0.25;
        for(size_t i=1; i<I-1; i++)
        {
            RHS[j*I+i]=-dx*dy*((Fx[j*I+i+1]-Fx[j*I+i-1])*Inv2Dx+(Fy[(j+1)*I+i]-Fy[(j-1)*I+i])*Inv2Dy+Div[j*I+i]/dt+nu*((Div[j*I+i-1]-2*Div[j*I+i]+Div[j*I+i+1])*InvDx2+(Div[(j-1)*I+i]-2*Div[j*I+i]+Div[(j+1)*I+i])*InvDy2))*0.25;
        }
        RHS[(j+1)*I-1]=RHS[j*I];
    }
    //Last row
    for(size_t i=0; i<I; i++)
    {
        RHS[(J-1)*I+i]=RHS[i];
    }

    // Iterative solver for Laplacian for Pressure
    // Stops when it reaches maximum number of iterations defined by MaxIter, or when difference between steps is lower than tolerance defined by PTol
    while (nIter<MaxIter && Diff_RHS>PTol)
    {
        S_RHS=0;
        //First row
        P[0]=(P[I-2]+P[I]+P[1]+P[(J-2)*I])*0.25+RHS[0];
        for(size_t i=1; i<I-1; i++)
        {
            P[i]=(P[i-1]+P[I+i]+P[i+1]+P[(J-2)*I+i])*0.25+RHS[i];
        }
        P[I-1]=P[0];
        //All inside
        for(size_t j=1; j<J-1; j++)
        {
            P[j*I]=(P[(j-1)*I]+P[(j+1)*I-2]+P[(j+1)*I]+P[j*I+1])*0.25+RHS[j*I];
            for(size_t i=1; i<I-1; i++)
            {
                P[j*I+i]=(P[(j-1)*I+i]+P[j*I+i-1]+P[j*I+i+1]+P[(j+1)*I+i])*0.25+RHS[j*I+i];
            }
            P[(j+1)*I-1]=P[j*I];
        }
        P[(J-1)*I]=P[0];
        for(size_t i=1; i<I-1; i++)
        {
            P[(J-1)*I+i]=P[i];
        }
        P[J*I-1]=P[0];
        // Calculating difference for stopping the iteration process
        Diff_M[0]=(P[I-2]-2*P[0]+P[1])*0.25+(P[(J-2)*I]-2*P[0]+P[I])*0.25+RHS[0];
        S_RHS=S_RHS+Diff_M[0]*Diff_M[0];
        for(size_t i=1; i<I-1; i++)
        {
            Diff_M[i]=(P[i-1]-2*P[i]+P[i+1])*0.25+(P[(J-2)*I+i]-2*P[i]+P[I+i])*0.25+RHS[i];
            S_RHS=S_RHS+Diff_M[i]*Diff_M[i];
        }
        Diff_M[I-1]=Diff_M[0];
        for(size_t j=1; j<J-1; j++)
        {
            Diff_M[j*I]=(P[(j+1)*I-2]-2*P[j*I]+P[j*I+1])*0.25+(P[(j-1)*I]-2*P[j*I]+P[(j+1)*I])*0.25+RHS[j*I];
            S_RHS=S_RHS+Diff_M[j*I]*Diff_M[j*I];
            for(size_t i=1; i<I-1; i++)
            {
                Diff_M[j*I+i]=(P[j*I+i-1]-2*P[j*I+i]+P[j*I+i+1])*0.25+(P[(j-1)*I+i]-2*P[j*I+i]+P[(j+1)*I+i])*0.25+RHS[j*I+i];
                S_RHS=S_RHS+Diff_M[j*I+i]*Diff_M[j*I+i];
            }
            Diff_M[(j+1)*I-1]=Diff_M[j*I];
        }
        for(size_t i=0; i<I; i++)
        {
            Diff_M[(J-1)*I+i]=Diff_M[i];
        }
        Diff_RHS=sqrt(S_RHS/((I-1)*(J-1)));
        nIter++;
    }

    // Normalization of the Pressure. We are only interested in the gradient of Pressure so we set mean value to 0.
    double Sint=0;
    for(size_t i=0; i<I-1; i++)
    {
        for(size_t j=0; j<J-1; j++)
        {
            Sint=Sint+P[j*I+i];
        }
    }
    for(size_t i=0; i<I; i++)
    {
        for(size_t j=0; j<J; j++)
        {
            P[j*I+i]=P[j*I+i]-(Sint/((J-1)*(I-1)));
        }
    }
    *nIterStep=nIter-1; // Saving number of iterations for this step.

    TimeEnd = clock();
    TimeSpent = ((double) (TimeEnd - TimeStart)) / CLOCKS_PER_SEC;
    free(RHS); free(Diff_M);
    return TimeSpent;
}

double Step(size_t I, size_t J, double dx, double dy, double dt, double eps, double nu, double cG,
            double *Vx, double *Vy, double *Phi, double *C_RT, double *C_RD, double *C_G, double *C_Gc, double *P, double *gPhi, double *gXPhi, double *gYPhi, double *nX, double *nY, double *Div, double *Fx, double *Fy, double *K, double *UB, double *US, double *FxB, double *FyB, double *FxS, double *FyS, double *gXC_RT, double *gYC_RT, double *gXC_RD, double *gYC_RD, double *gXC_G, double *gYC_G, double *gXC_Gc, double *gYC_Gc, double *LapPhi, double *LapUS, double *LapUB, double *LapC_RD, double *LapC_G, double *LapC_RT, double *LapC_Gc, double *RMaxRat,
            double D_RD, double D_RT, double D_G, double D_Gc, double k1, double k2, double k3, double k11, double k12,
            double *Vx_1, double *Vy_1, double *Phi_1, double *C_RT_1, double *C_RD_1, double *C_G_1, double *C_Gc_1, double *VnsX_1, double *VnsY_1)
{
    // This functions evolves the system by single step dt.
    // First group of arguments of this function (I, J, dx, dy, dt, eps, nu, cG) are parameters of the simulation.
    // Second group of arguments of this function (Vx, Vy, Phi, C_RT, C_RD, C_G, C_Gc, P, gPhi, gXPhi, gYPhi, nX, nY, Div, Fx, Fy, K, UB, US, FxB, FyB, FxS, FyS, gXC_RT, gYC_RT, gXC_RD, gYC_RD, gXC_G, gYC_G, gXC_Gc, gYC_Gc, LapPhi, LapUS, LapUB, LapC_RD, LapC_G, LapC_RT, LapC_Gc) are supplied from the previous step or were calculated in preparation function
    // Third group of arguments are reaction constants and diffusion coefficients (D_RD, D_RT, D_G, D_Gc, k1, k2, k3, k11, k12)
    // Fourth group of arguments of this function (Vx_1, Vy_1, Phi_1, C_RT_1, C_RD_1, C_G_1, C_Gc_1, VnsX_1, VnsY_1) will be computed in this function.

    //Variables for measuring time taken execution of this function.
    double TimeSpent;
    clock_t TimeStart;
    clock_t TimeEnd;

    TimeStart = clock();

    double InvDx2 = 1.0/(dx*dx);
    double InvDy2 = 1.0/(dy*dy);
    double InvDx = 1.0/dx;
    double InvDy = 1.0/dy;

    // Computation of time derivatives for Velocity
    // Declaration of time derivatives matrices/vectors
    double dVx[(I-1)*J];
    double dVy[I*(J-1)];
    // dVx (Staggered, must be computed separately)
    // First row
    dVx[0]=nu*((Vx[I-2]-2*Vx[0]+Vx[1])*InvDx2+(Vx[(J-2)*(I-1)]-2*Vx[0]+Vx[I-1])*InvDy2)-(P[1]-P[0])*InvDx+(Fx[1]+Fx[0])*0.5;
    for(size_t i=1; i<I-2; i++)
    {
        dVx[i]=nu*((Vx[i-1]-2*Vx[i]+Vx[i+1])*InvDx2+(Vx[(J-2)*(I-1)+i]-2*Vx[i]+Vx[(I-1)+i])*InvDy2)-(P[i+1]-P[i])*InvDx+(Fx[i+1]+Fx[i])*0.5;
    }
    dVx[I-2]=nu*((Vx[I-3]-2*Vx[I-2]+Vx[0])*InvDx2+(Vx[(J-1)*(I-1)-1]-2*Vx[(I-1)-1]+Vx[2*(I-1)-1])*InvDy2)-(P[I-1]-P[I-2])*InvDx+(Fx[I-1]+Fx[I-2])*0.5;
    // All inside
    for(size_t j=1; j<J-1; j++)
    {
        dVx[j*(I-1)]=nu*((Vx[(j+1)*(I-1)-1]-2*Vx[j*(I-1)]+Vx[j*(I-1)+1])*InvDx2+(Vx[(j-1)*(I-1)]-2*Vx[j*(I-1)]+Vx[(j+1)*(I-1)])*InvDy2)-(P[j*I+1]-P[j*I])*InvDx+(Fx[j*I+1]+Fx[j*I])*0.5;
        for(size_t i=1; i<I-2; i++)
        {
            dVx[j*(I-1)+i]=nu*((Vx[j*(I-1)+i-1]-2*Vx[j*(I-1)+i]+Vx[j*(I-1)+i+1])*InvDx2+(Vx[(j-1)*(I-1)+i]-2*Vx[j*(I-1)+i]+Vx[(j+1)*(I-1)+i])*InvDy2)-(P[j*I+i+1]-P[j*I+i])*InvDx+(Fx[j*I+i+1]+Fx[j*I+i])*0.5;
        }
        dVx[(j+1)*(I-1)-1]=nu*((Vx[(j+1)*(I-1)-2]-2*Vx[(j+1)*(I-1)-1]+Vx[j*(I-1)])*InvDx2+(Vx[j*(I-1)-1]-2*Vx[(j+1)*(I-1)-1]+Vx[(j+2)*(I-1)-1])*InvDy2)-(P[(j+1)*I-1]-P[(j+1)*I-2])*InvDx+(Fx[(j+1)*I-1]+Fx[(j+1)*I-2])*0.5;
    }
    // Last row
    for(size_t i=0; i<I-1; i++)
    {
        dVx[(J-1)*(I-1)+i]=dVx[i];
    }

    // dVy (Staggered, must be computed separately)
    // First row
    dVy[0]=nu*((Vy[I-2]-2*Vy[0]+Vy[1])*InvDx2+(Vy[(J-2)*I]-2*Vy[0]+Vy[I])*InvDy2)-(P[I]-P[0])*InvDy+(Fy[I]+Fy[0])*0.5;
    for(size_t i=1; i<I-1; i++)
    {
        dVy[i]=nu*((Vy[i-1]-2*Vy[i]+Vy[i+1])*InvDx2+(Vy[(J-2)*I+i]-2*Vy[i]+Vy[I+i])*InvDy2)-(P[I+i]-P[i])*InvDy+(Fy[I+i]+Fy[i])*0.5;
    }
    dVy[I-1]=dVy[0];
    // All inside
    for(size_t j=1; j<J-2; j++)
    {
        dVy[j*I]=nu*((Vy[(j+1)*I-2]-2*Vy[j*I]+Vy[j*I+1])*InvDx2+(Vy[(j-1)*I]-2*Vy[j*I]+Vy[(j+1)*I])*InvDy2)-(P[(j+1)*I]-P[j*I])*InvDy+(Fy[(j+1)*I]+Fy[j*I])*0.5;
        for(size_t i=1; i<I-1; i++)
        {
            dVy[j*I+i]=nu*((Vy[j*I+i-1]-2*Vy[j*I+i]+Vy[j*I+i+1])*InvDx2+(Vy[(j-1)*I+i]-2*Vy[j*I+i]+Vy[(j+1)*I+i])*InvDy2)-(P[(j+1)*I+i]-P[j*I+i])*InvDy+(Fy[(j+1)*I+i]+Fy[j*I+i])*0.5;
        }
        dVy[(j+1)*I-1]=dVy[j*I];
    }
    // Last row
    dVy[(J-2)*I]=nu*((Vy[(J-1)*I-2]-2*Vy[(J-2)*I]+Vy[(J-2)*I+1])*InvDx2+(Vy[(J-3)*I]-2*Vy[(J-2)*I]+Vy[0])*InvDy2)-(P[(J-1)*I]-P[(J-2)*I])*InvDy+(Fy[(J-1)*I]+Fy[(J-2)*I])*0.5;
    for(size_t i=1; i<I-1; i++)
    {
        dVy[(J-2)*I+i]=nu*((Vy[(J-2)*I+i-1]-2*Vy[(J-2)*I+i]+Vy[(J-2)*I+i+1])*InvDx2+(Vy[(J-3)*I+i]-2*Vy[(J-2)*I+i]+Vy[i])*InvDy2)-(P[(J-1)*I+i]-P[(J-2)*I+i])*InvDy+(Fy[(J-1)*I+i]+Fy[(J-2)*I+i])*0.5;
    }
    dVy[(J-1)*I-1]=dVy[(J-2)*I];

    // Evolution of Velocity to next step.
    // This is written separately because of clarity. It can be carefully combined for better performance.
    // Vx (Staggered, must be computed separately)
    for(size_t j=0; j<J-1; j++)
    {
        for(size_t i=0; i<I-1; i++)
        {
            Vx_1[j*(I-1)+i]=Vx[j*(I-1)+i]+dt*dVx[j*(I-1)+i];
        }
    }
    for(size_t i=0; i<I-1; i++)
    {
        Vx_1[(J-1)*(I-1)+i]=Vx_1[i];
    }

    // Vy (Staggered, must be computed separately)
    for(size_t j=0; j<J-1; j++)
    {
        for(size_t i=0; i<I-1; i++)
        {
            Vy_1[j*I+i]=Vy[j*I+i]+dt*dVy[j*I+i];
        }
        Vy_1[(j+1)*I-1]=Vy_1[j*I];
    }

    // Computation of time derivatives for Phi, C_RT, C_Gc, C_RD, C_G
    // Declaration of time derivatives matrices/vectors
    double dPhi[I*J];
    double dC_RT[I*J];
    double dC_RD[I*J];
    double dC_Gc[I*J];
    double dC_G[I*J];

    //Phi
    // First Row
    dPhi[0]=-((Vx[0]+Vx[I-2])*0.5)*gXPhi[0]-((Vy[0]+Vy[(J-2)*I])*0.5)*gYPhi[0];
    for(size_t i=1; i<I-1; i++)
    {
        dPhi[i]=-((Vx[i]+Vx[i-1])*0.5)*gXPhi[i]-((Vy[i]+Vy[(J-2)*I+i])*0.5)*gYPhi[i];
    }
    dPhi[I-1]=dPhi[0];
    // All inside
    for(size_t j=1; j<J-1; j++)
    {
        dPhi[j*I]=-((Vx[j*(I-1)]+Vx[(j+1)*(I-1)-1])*0.5)*gXPhi[j*I]-((Vy[j*I]+Vy[(j-1)*I])*0.5)*gYPhi[j*I];
        for(size_t i=1; i<I-1; i++)
        {
            dPhi[j*I+i]=-((Vx[j*(I-1)+i]+Vx[j*(I-1)+i-1])*0.5)*gXPhi[j*I+i]-((Vy[j*I+i]+Vy[(j-1)*I+i])*0.5)*gYPhi[j*I+i];
        }
        dPhi[(j+1)*I-1]=dPhi[j*I];
    }
    // Last Row
    for(size_t i=0; i<I; i++)
    {
        dPhi[(J-1)*I+i]=dPhi[i];
    }

    // RT
    // First Row
    dC_RT[0]=D_RT*LapC_RT[0]-C_RT[0]*Div[0]-gXC_RT[0]*(((Vx[0]+Vx[I-2])*0.5)-D_RT*FxS[0])-gYC_RT[0]*(((Vy[0]+Vy[(J-2)*I])*0.5)-D_RT*FyS[0])+D_RT*C_RT[0]*LapUS[0];
    for(size_t i=1; i<I-1; i++)
    {
        dC_RT[i]=D_RT*LapC_RT[i]-C_RT[i]*Div[i]-gXC_RT[i]*(((Vx[i]+Vx[i-1])*0.5)-D_RT*FxS[i])-gYC_RT[i]*(((Vy[i]+Vy[(J-2)*I+i])*0.5)-D_RT*FyS[i])+D_RT*C_RT[i]*LapUS[i];
    }
    dC_RT[I-1]=dC_RT[0];
    // All inside
    for(size_t j=1; j<J-1; j++)
    {
        dC_RT[j*I]=D_RT*LapC_RT[j*I]-C_RT[j*I]*Div[j*I]-gXC_RT[j*I]*(((Vx[j*(I-1)]+Vx[(j+1)*(I-1)-1])*0.5)-D_RT*FxS[j*I])-gYC_RT[j*I]*(((Vy[j*I]+Vy[(j-1)*I])*0.5)-D_RT*FyS[j*I])+D_RT*C_RT[j*I]*LapUS[j*I];
        for(size_t i=1; i<I-1; i++)
        {
            dC_RT[j*I+i]=D_RT*LapC_RT[j*I+i]-C_RT[j*I+i]*Div[j*I+i]-gXC_RT[j*I+i]*(((Vx[j*(I-1)+i]+Vx[j*(I-1)+i-1])*0.5)-D_RT*FxS[j*I+i])-gYC_RT[j*I+i]*(((Vy[j*I+i]+Vy[(j-1)*I+i])*0.5)-D_RT*FyS[j*I+i])+D_RT*C_RT[j*I+i]*LapUS[j*I+i];
        }
        dC_RT[(j+1)*I-1]=dC_RT[j*I];
    }
    // Last Row
    for(size_t i=0; i<I; i++)
    {
        dC_RT[(J-1)*I+i]=dC_RT[i];
    }

    // Gc
    // First Row
    dC_Gc[0]=D_Gc*LapC_Gc[0]-C_Gc[0]*Div[0]-gXC_Gc[0]*(((Vx[0]+Vx[I-2])*0.5)-D_Gc*FxS[0])-gYC_Gc[0]*(((Vy[0]+Vy[(J-2)*I])*0.5)-D_Gc*FyS[0])+D_Gc*C_Gc[0]*LapUS[0];
    for(size_t i=1; i<I-1; i++)
    {
        dC_Gc[i]=D_Gc*LapC_Gc[i]-C_Gc[i]*Div[i]-gXC_Gc[i]*(((Vx[i]+Vx[i-1])*0.5)-D_Gc*FxS[i])-gYC_Gc[i]*(((Vy[i]+Vy[(J-2)*I+i])*0.5)-D_Gc*FyS[i])+D_Gc*C_Gc[i]*LapUS[i];
    }
    dC_Gc[I-1]=dC_Gc[0];
    // All inside
    for(size_t j=1; j<J-1; j++)
    {
        dC_Gc[j*I]=D_Gc*LapC_Gc[j*I]-C_Gc[j*I]*Div[j*I]-gXC_Gc[j*I]*(((Vx[j*(I-1)]+Vx[(j+1)*(I-1)-1])*0.5)-D_Gc*FxS[j*I])-gYC_Gc[j*I]*(((Vy[j*I]+Vy[(j-1)*I])*0.5)-D_Gc*FyS[j*I])+D_Gc*C_Gc[j*I]*LapUS[j*I];
        for(size_t i=1; i<I-1; i++)
        {
            dC_Gc[j*I+i]=D_Gc*LapC_Gc[j*I+i]-C_Gc[j*I+i]*Div[j*I+i]-gXC_Gc[j*I+i]*(((Vx[j*(I-1)+i]+Vx[j*(I-1)+i-1])*0.5)-D_Gc*FxS[j*I+i])-gYC_Gc[j*I+i]*(((Vy[j*I+i]+Vy[(j-1)*I+i])*0.5)-D_Gc*FyS[j*I+i])+D_Gc*C_Gc[j*I+i]*LapUS[j*I+i];
        }
        dC_Gc[(j+1)*I-1]=dC_Gc[j*I];
    }
    // Last Row
    for(size_t i=0; i<I; i++)
    {
        dC_Gc[(J-1)*I+i]=dC_Gc[i];
    }

    // RD
    // First Row
    dC_RD[0]=D_RD*LapC_RD[0]-C_RD[0]*Div[0]-gXC_RD[0]*(((Vx[0]+Vx[I-2])*0.5)-D_RD*FxB[0])-gYC_RD[0]*(((Vy[0]+Vy[(J-2)*I])*0.5)-D_RD*FyB[0])+D_RD*C_RD[0]*LapUB[0];
    for(size_t i=1; i<I-1; i++)
    {
        dC_RD[i]=D_RD*LapC_RD[i]-C_RD[i]*Div[i]-gXC_RD[i]*(((Vx[i]+Vx[i-1])*0.5)-D_RD*FxB[i])-gYC_RD[i]*(((Vy[i]+Vy[(J-2)*I+i])*0.5)-D_RD*FyB[i])+D_RD*C_RD[i]*LapUB[i];
    }
    dC_RD[I-1]=dC_RD[0];
    // All inside
    for(size_t j=1; j<J-1; j++)
    {
        dC_RD[j*I]=D_RD*LapC_RD[j*I]-C_RD[j*I]*Div[j*I]-gXC_RD[j*I]*(((Vx[j*(I-1)]+Vx[(j+1)*(I-1)-1])*0.5)-D_RD*FxB[j*I])-gYC_RD[j*I]*(((Vy[j*I]+Vy[(j-1)*I])*0.5)-D_RD*FyB[j*I])+D_RD*C_RD[j*I]*LapUB[j*I];
        for(size_t i=1; i<I-1; i++)
        {
            dC_RD[j*I+i]=D_RD*LapC_RD[j*I+i]-C_RD[j*I+i]*Div[j*I+i]-gXC_RD[j*I+i]*(((Vx[j*(I-1)+i]+Vx[j*(I-1)+i-1])*0.5)-D_RD*FxB[j*I+i])-gYC_RD[j*I+i]*(((Vy[j*I+i]+Vy[(j-1)*I+i])*0.5)-D_RD*FyB[j*I+i])+D_RD*C_RD[j*I+i]*LapUB[j*I+i];
        }
        dC_RD[(j+1)*I-1]=dC_RD[j*I];
    }
    // Last Row
    for(size_t i=0; i<I; i++)
    {
        dC_RD[(J-1)*I+i]=dC_RD[i];
    }

    // G
    // First Row
    dC_G[0]=D_G*LapC_G[0]-C_G[0]*Div[0]-gXC_G[0]*(((Vx[0]+Vx[I-2])*0.5)-D_G*FxB[0])-gYC_G[0]*(((Vy[0]+Vy[(J-2)*I])*0.5)-D_G*FyB[0])+D_G*C_G[0]*LapUB[0];
    for(size_t i=1; i<I-1; i++)
    {
        dC_G[i]=D_G*LapC_G[i]-C_G[i]*Div[i]-gXC_G[i]*(((Vx[i]+Vx[i-1])*0.5)-D_G*FxB[i])-gYC_G[i]*(((Vy[i]+Vy[(J-2)*I+i])*0.5)-D_G*FyB[i])+D_G*C_G[i]*LapUB[i];
    }
    dC_G[I-1]=dC_G[0];
    // All inside
    for(size_t j=1; j<J-1; j++)
    {
        dC_G[j*I]=D_G*LapC_G[j*I]-C_G[j*I]*Div[j*I]-gXC_G[j*I]*(((Vx[j*(I-1)]+Vx[(j+1)*(I-1)-1])*0.5)-D_G*FxB[j*I])-gYC_G[j*I]*(((Vy[j*I]+Vy[(j-1)*I])*0.5)-D_G*FyB[j*I])+D_G*C_G[j*I]*LapUB[j*I];
        for(size_t i=1; i<I-1; i++)
        {
            dC_G[j*I+i]=D_G*LapC_G[j*I+i]-C_G[j*I+i]*Div[j*I+i]-gXC_G[j*I+i]*(((Vx[j*(I-1)+i]+Vx[j*(I-1)+i-1])*0.5)-D_G*FxB[j*I+i])-gYC_G[j*I+i]*(((Vy[j*I+i]+Vy[(j-1)*I+i])*0.5)-D_G*FyB[j*I+i])+D_G*C_G[j*I+i]*LapUB[j*I+i];
        }
        dC_G[(j+1)*I-1]=dC_G[j*I];
    }
    // Last Row
    for(size_t i=0; i<I; i++)
    {
        dC_G[(J-1)*I+i]=dC_G[i];
    }

    // Reactions
    for(size_t j=0;j<J;j++)
    {
        for(size_t i=0;i<I;i++)
        {
            dC_RD[j*I+i]=dC_RD[j*I+i]+(gPhi[j*I+i])*(k3*C_Gc[j*I+i]-C_RD[j*I+i]*(1-RMaxRat[j*I+i])*(k1+k11*C_RT[j*I+i]+k12*C_Gc[j*I+i]));
            dC_RT[j*I+i]=dC_RT[j*I+i]+(gPhi[j*I+i])*(-k2*C_RT[j*I+i]*C_G[j*I+i]+C_RD[j*I+i]*(1-RMaxRat[j*I+i])*(k1+k11*C_RT[j*I+i]+k12*C_Gc[j*I+i]));
            dC_G[j*I+i]=dC_G[j*I+i]+(gPhi[j*I+i])*(k3*C_Gc[j*I+i]-k2*C_RT[j*I+i]*C_G[j*I+i]);
            dC_Gc[j*I+i]=dC_Gc[j*I+i]+(gPhi[j*I+i])*(k2*C_RT[j*I+i]*C_G[j*I+i]-k3*C_Gc[j*I+i]);
        }
    }

    dC_RD[I-1]=dC_RD[0];
    dC_RD[(J-1)*I]=dC_RD[0];
    dC_RD[J*I-1]=dC_RD[0];
    dC_RT[I-1]=dC_RT[0];
    dC_RT[(J-1)*I]=dC_RT[0];
    dC_RT[J*I-1]=dC_RT[0];
    dC_G[I-1]=dC_G[0];
    dC_G[(J-1)*I]=dC_G[0];
    dC_G[J*I-1]=dC_G[0];
    dC_Gc[I-1]=dC_Gc[0];
    dC_Gc[(J-1)*I]=dC_Gc[0];
    dC_Gc[J*I-1]=dC_Gc[0];

    // Evolution of Phi, C_RT, C_RD, C_G and C_Gc to next step.

    //Phi
    for(size_t j=0; j<J; j++)
    {
        for(size_t i=0; i<I-1; i++)
        {
            Phi_1[j*I+i]=Phi[j*I+i]+dt*dPhi[j*I+i];
        }
        Phi_1[(j+1)*I-1]=Phi_1[j*I];
    }
    for(size_t i=0; i<I; i++)
    {
        Phi_1[(J-1)*I+i]=Phi_1[i];
    }
    // RT
    for(size_t j=0; j<J; j++)
    {
        for(size_t i=0; i<I-1; i++)
        {
            C_RT_1[j*I+i]=C_RT[j*I+i]+dt*dC_RT[j*I+i];
        }
        C_RT_1[(j+1)*I-1]=C_RT_1[j*I];
    }
    for(size_t i=0; i<I; i++)
    {
        C_RT_1[(J-1)*I+i]=C_RT_1[i];
    }
    // RD
    for(size_t j=0; j<J; j++)
    {
        for(size_t i=0; i<I-1; i++)
        {
            C_RD_1[j*I+i]=C_RD[j*I+i]+dt*dC_RD[j*I+i];
        }
        C_RD_1[(j+1)*I-1]=C_RD_1[j*I];
    }
    for(size_t i=0; i<I; i++)
    {
        C_RD_1[(J-1)*I+i]=C_RD_1[i];
    }
    // G
    for(size_t j=0; j<J; j++)
    {
        for(size_t i=0; i<I-1; i++)
        {
            C_G_1[j*I+i]=C_G[j*I+i]+dt*dC_G[j*I+i];
        }
        C_G_1[(j+1)*I-1]=C_G_1[j*I];
    }
    for(size_t i=0; i<I; i++)
    {
        C_G_1[(J-1)*I+i]=C_G_1[i];
    }
    // Gc
    for(size_t j=0; j<J; j++)
    {
        for(size_t i=0; i<I-1; i++)
        {
            C_Gc_1[j*I+i]=C_Gc[j*I+i]+dt*dC_Gc[j*I+i];
        }
        C_Gc_1[(j+1)*I-1]=C_Gc_1[j*I];
    }
    for(size_t i=0; i<I; i++)
    {
        C_Gc_1[(J-1)*I+i]=C_Gc_1[i];
    }

    // Computing non-Staggered velocity for saving
    VnsX_1[0]=(Vx_1[0]+Vx_1[I-2])*0.5;
    VnsY_1[0]=(Vy_1[0]+Vy_1[(J-2)*I])*0.5;
    for(size_t i=1; i<I-1; i++)
    {
        VnsX_1[i]=(Vx_1[i]+Vx_1[i-1])*0.5;
        VnsY_1[i]=(Vy_1[i]+Vy_1[(J-2)*I+i])*0.5;
    }
    VnsX_1[I-1]=VnsX_1[0];
    VnsY_1[I-1]=VnsY_1[0];

    for(size_t j=1; j<J-1; j++)
    {
        VnsX_1[j*I]=(Vx_1[j*(I-1)]+Vx_1[(j+1)*(I-1)-1])*0.5;
        VnsY_1[j*I]=(Vy_1[j*I]+Vy_1[(j-1)*I])*0.5;
        for(size_t i=1; i<I-1; i++)
        {
            VnsX_1[j*I+i]=(Vx_1[j*(I-1)+i]+Vx_1[j*(I-1)+i-1])*0.5;
            VnsY_1[j*I+i]=(Vy_1[j*I+i]+Vy_1[(j-1)*I+i])*0.5;
        }
        VnsX_1[(j+1)*I-1]=VnsX_1[j*I];
        VnsY_1[(j+1)*I-1]=VnsY_1[j*I];
    }
    for(size_t i=0; i<I; i++)
    {
        VnsX_1[(J-1)*I+i]=VnsX_1[i];
        VnsY_1[(J-1)*I+i]=VnsY_1[i];
    }

    TimeEnd = clock();
    TimeSpent = ((double) (TimeEnd - TimeStart)) / CLOCKS_PER_SEC;
    return TimeSpent;
}
void Trace(size_t I, size_t J, int nTracers, double *TracerPosX, double *TracerPosY, double *X, double *Y, double dx, double dy, double dt, double *VnsX, double *VnsY)
{
    // Function for updating tracer positions.
    for(int k=0; k<nTracers; k++)
    {
        // Determining the bottom left corer of the cell tracer is currently in
        size_t ii=(size_t) floor(TracerPosX[k]/dx);
        size_t jj=(size_t) floor(TracerPosY[k]/dy);
        // Calculating fractional position inside the cell
        double Frac_x=(TracerPosX[k]-X[ii])/dx;
        double Frac_y=(TracerPosY[k]-Y[jj])/dy;
        // Calculating (interpolating) velocity values at fractional positions.
        double VX=Interpolate(Frac_x,Frac_y,VnsX[jj*I+ii],VnsX[jj*I+ii+1],VnsX[(jj+1)*I+ii],VnsX[(jj+1)*I+ii+1]);
        double VY=Interpolate(Frac_x,Frac_y,VnsY[jj*I+ii],VnsY[jj*I+ii+1],VnsY[(jj+1)*I+ii],VnsY[(jj+1)*I+ii+1]);
        // Evolving tracer particle based on interpolated velocities.
        TracerPosX[k]=TracerPosX[k]+VX*dt;
        TracerPosY[k]=TracerPosY[k]+VY*dt;
        // Applying periodic boundary conditions if necessary
        if (TracerPosX[k] > (I - 1) * dx)  // Loop around if x exceeds domain
        {
            TracerPosX[k] = TracerPosX[k] - (I - 1) * dx;
        }
        else if (TracerPosX[k] < 0)  // Loop around if x becomes negative
        {
            TracerPosX[k] = TracerPosX[k] + (I - 1) * dx;
        }

        if (TracerPosY[k] > (J - 1) * dy)  // Loop around if y exceeds domain
        {
            TracerPosY[k] = TracerPosY[k] - (J - 1) * dy;
        }
        else if (TracerPosY[k] < 0)  // Loop around if y becomes negative
        {
            TracerPosY[k] = TracerPosY[k] + (J - 1) * dy;
        }
    }
}
int SaveTracers(int nTracers, char TracerFileNames[][100], double *TracerPosX, double *TracerPosY, double t)
{
    // Function for saving Tracer positions to file.
    for(int k=0; k<nTracers; k++)
    {
        FILE *TracerFile = fopen(TracerFileNames[k], "ab");
        if (!TracerFile)
        {
            printf("For Tracer file: %s\n",TracerFileNames[k]);
            perror("Error opening Tracer file.\n");
            // This return value will trigger clean up of memory and exit from simulation function.
            return -1;
        }
        // Writing to file
        fwrite(&t, sizeof(double), 1, TracerFile);
        fwrite(&TracerPosX[k], sizeof(double), 1, TracerFile);
        fwrite(&TracerPosY[k], sizeof(double), 1, TracerFile);
        // Forcing to write immediately.
        fflush(TracerFile);
        fclose(TracerFile);
    }
    return 0;
}
void SaveMatrix(const char *SaveFileName, const char *MatName, size_t SaveCycle, size_t I, size_t J, double *M)
{
    // Function for saving matrices to NetCDF file

    int MatID, ncID;
    size_t Start[3], Count[3];

    nc_open(SaveFileName, NC_WRITE, &ncID);
    nc_inq_varid(ncID, MatName, &MatID);

    // Define the Start and Count
    Start[0] = SaveCycle;  // Time index where to append
    Start[1] = 0;         // Starting at the first row (x-dimension)
    Start[2] = 0;         // Starting at the first column (y-dimension)

    Count[0] = 1;         // One time step
    Count[1] = I;        // All rows in the x-dimension
    Count[2] = J;        // All columns in the y-dimension

    //Converting Vector to Matrix indexing
    double Matrix[I][J]; // Can this stay like this?????????????????????????
    for(size_t j=0;j<J;j++)
    {
        for(size_t i=0;i<I;i++)
        {
            Matrix[i][j]=M[j*I+i];
        }
    }

    nc_put_vara_double(ncID, MatID, Start, Count, &Matrix[0][0]);
    nc_close(ncID);
}
void SaveState(int Cluster, double PrctSave, double PrctTrig, double PrctDone, double TimeLeft,
               const char *SaveFileName, size_t SaveCycle, size_t I, size_t J, double t,
               double *VnsX, double *VnsY, double *VsX, double *VsY, double *VsX_1, double *VsY_1, double *Phi, double *Phi_1, double *C_RD, double *C_RT, double *C_G, double *C_Gc, double *P, double TimeSpentStep, double TimeSpentPrepStep)
{
    // This functions saves part or whole state of the simulation on every PctSave% of simulation finished.
    // First group of arguments (PctSave, PctTrig, PctDone, TimeLeft) defines when to save the full state. PctTrig not used.
    // Second group of arguments (SaveFileName, SaveCycle, t) define file to save to and position in time vector and current time
    // Third group of arguments (VnsX, VnsY, VsX, VsY, Phi, C_RD, C_RT, C_G, C_Gc, P) are the solution Matrices to be saved

    //Displaying percent finished.
    double TotSec = TimeLeft;
    int Hours, Minutes, Seconds;
    Hours=(int) floor(TotSec/3600);
    TotSec=TotSec-(Hours*3600);
    Minutes=(int) floor(TotSec/60);
    Seconds=(int)floor(TotSec-(Minutes*60));
    printf("%2.2lf%% Done! Approximately %3d hours %2d minutes %2d seconds left.\r",PrctDone*100,Hours,Minutes,Seconds);
    fflush(stdout);
    // Next commented section can be added if it is needed to suppress displaying of percent compleated.
//    if(Cluster!=1)
//    {
//        printf("%2.2lf%% Done!\r",PrctDone*100);
//        fflush(stdout);
//    }

    // Saving solutions
    SaveMatrix(SaveFileName,"VnsX",SaveCycle,I,J,VnsX);
    SaveMatrix(SaveFileName,"VnsY",SaveCycle,I,J,VnsY);
    SaveMatrix(SaveFileName,"VsX",SaveCycle,I-1,J,VsX);
    SaveMatrix(SaveFileName,"VsY",SaveCycle,I,J-1,VsY);
    SaveMatrix(SaveFileName,"VsX_1",SaveCycle,I-1,J,VsX_1);
    SaveMatrix(SaveFileName,"VsY_1",SaveCycle,I,J-1,VsY_1);
    SaveMatrix(SaveFileName,"Phi",SaveCycle,I,J,Phi);
    SaveMatrix(SaveFileName,"Phi_1",SaveCycle,I,J,Phi_1);
    SaveMatrix(SaveFileName,"RD",SaveCycle,I,J,C_RD);
    SaveMatrix(SaveFileName,"RT",SaveCycle,I,J,C_RT);
    SaveMatrix(SaveFileName,"G",SaveCycle,I,J,C_G);
    SaveMatrix(SaveFileName,"Gc",SaveCycle,I,J,C_Gc);
    SaveMatrix(SaveFileName,"P",SaveCycle,I,J,P);

    // Saving Time at saving point
    int ncID, TimeVecID;
    size_t Start[2], Count[2];
    nc_open(SaveFileName, NC_WRITE, &ncID);
    nc_inq_varid(ncID, "Time", &TimeVecID);

    Start[0] = SaveCycle;
    Start[1] = 0;
    Count[0] = 1;
    Count[1] = 1;
    nc_put_vara_double(ncID, TimeVecID, Start, Count, &t);

    // Saving computation time
    double Temp[2]={TimeSpentPrepStep,TimeSpentStep};
    SaveMatrix(SaveFileName,"SimulationTime",SaveCycle,2,1,Temp);
    nc_close(ncID);
}
double simulation(int SolutionIdx, double Time, int Cluster, const char *SaveFileName, int NumberOfSaveCycles, int NumberOfDoubleStep, double PrctSave,
                  int nTracersBulk, int nTracersOut, double *TracerPositionBx, double *TracerPositionBy, double *TracerPositionOx, double *TracerPositionOy, char TracersBulkFileNames[][100], char TracersOutFileNames[][100],
                  size_t I, size_t J, double dx, double dy, double dt, double eps, double nu, double cG,
                  double CO, double vBB, double vBS, int MaxIter, double PTol, int *nIterStepVec,
                  double Si0, double kSi, double kC, double Beta, double Alpha,
                  double D_RD, double D_RT, double D_G, double D_Gc, double k1, double k2, double k3, double k11, double k12, double R_Max,
                  double *P, double *Vx, double *Vy, double *Phi, double *C_RT, double *C_RD, double *C_G, double *C_Gc, double *X, double *Y)
{
    // This is a function for simulating the system using PrepStep and Prep.
    // First group or arguments (SaveFileName, NumberOfSaveCycles, NumberOfDoubleStep, PrctTrig) defines Name of a file
        // for saving solution, calculated number of saving steps and number of steps in between saving,
        // percent of completed simulation at which saving of all matrices occurres (not implemented),
    // Second group or arguments (nTracersBulk, nTracersOut, TracerPositionBx, TracerPositionBy, TracerPositionOx, TracerPositionOy, TracersBulkFileNames, TracersOutFileNames) defines,
        // number of tracers in and outside the cell, their positions (new positions will overwrite the previous ones) and their respective file names.
    // Third group or arguments (I, J, dx, dy, dt, eps, nu, cG) defines number of spaces in the grid in x and y direction,
        // grid spacing in x and y direction, time spacing between steps,
        // parameter epislon defining width of the cell membrane,
        // viscosity of the fluid that carries the cell and
        // parameter gamma that defines the rate of correction (reinitialization) for conservative Level-Set evolution equation.
    // Fourth group or arguments (CO, vBB, vBS, MaxIter, PTol, nIterStepVec) defines cutoff value for calculation of gradient of Level-Set function,
        // values for cutting off potential for bulk and surface,
        // maximum number of iterations and Tolerance at which pressure calculation stops and
        // number of iterations taken for calculating pressure for each step.
    // Fifth group or arguments (Si0, kSi, kC, Beta, Alpha) defines base surface tension, rate at which surface tension changes with C_RT,
        // rate at which force (due to interaction with the surface) changes based on C_RT and
        // strength of the dissipation.
    // Sixth group or arguments (D_RD, D_RT, D_G, D_Gc, k1, k2, k3, k11, k12, R_Max) defines diffusion coefficients and reaction constants.
    // Seventh group or arguments (P, Vx, Vy, Phi, C_RT, C_RD, C_G, C_Gc) define initial conditions.

    // Variables for measuring time taken for the whole simulation to finish.
    double TimeSpent;
    clock_t TimeStart;
    clock_t TimeEnd;

    // Supplementary matrix definitions and initialization
    ALLOC_ARRAY(VnsX,double,I,J); ALLOC_ARRAY(VnsY,double,I,J); ALLOC_ARRAY(VnsX_1,double,I,J); ALLOC_ARRAY(VnsY_1,double,I,J);
    ALLOC_ARRAY(Vx_1,double,I-1,J); ALLOC_ARRAY(Vy_1,double,I,J-1); ALLOC_ARRAY(Div,double,I,J); ALLOC_ARRAY(Phi_1,double,I,J);
    ALLOC_ARRAY(C_RT_1,double,I,J); ALLOC_ARRAY(C_RD_1,double,I,J); ALLOC_ARRAY(C_G_1,double,I,J); ALLOC_ARRAY(C_Gc_1,double,I,J);
    ALLOC_ARRAY(gPhi,double,I,J); ALLOC_ARRAY(gXPhi,double,I,J); ALLOC_ARRAY(gYPhi,double,I,J);
    ALLOC_ARRAY(nX,double,I,J); ALLOC_ARRAY(nY,double,I,J); ALLOC_ARRAY(Fx,double,I,J); ALLOC_ARRAY(Fy,double,I,J);
    ALLOC_ARRAY(K,double,I,J); ALLOC_ARRAY(UB,double,I,J); ALLOC_ARRAY(US,double,I,J);
    ALLOC_ARRAY(FxB,double,I,J); ALLOC_ARRAY(FyB,double,I,J); ALLOC_ARRAY(FxS,double,I,J); ALLOC_ARRAY(FyS,double,I,J);
    ALLOC_ARRAY(gXC_RT,double,I,J); ALLOC_ARRAY(gYC_RT,double,I,J); ALLOC_ARRAY(gXC_RD,double,I,J); ALLOC_ARRAY(gYC_RD,double,I,J);
    ALLOC_ARRAY(gXC_G,double,I,J); ALLOC_ARRAY(gYC_G,double,I,J); ALLOC_ARRAY(gXC_Gc,double,I,J); ALLOC_ARRAY(gYC_Gc,double,I,J);
    ALLOC_ARRAY(LapPhi,double,I,J); ALLOC_ARRAY(LapUB,double,I,J); ALLOC_ARRAY(LapUS,double,I,J);
    ALLOC_ARRAY(LapC_RD,double,I,J); ALLOC_ARRAY(LapC_RT,double,I,J); ALLOC_ARRAY(LapC_G,double,I,J); ALLOC_ARRAY(LapC_Gc,double,I,J);
    ALLOC_ARRAY(RMaxRat,double,I,J); ALLOC_ARRAY(gXNu,double,I,J); ALLOC_ARRAY(gYNu,double,I,J);


    TimeStart = clock();

    int CurrentStep = 0;
    size_t SCStart = 1;
    double t = 0;
    double PrctDone=0;
    if(SolutionIdx >= 1)
    {
        CurrentStep = NumberOfDoubleStep*(SolutionIdx)+1;
        SCStart = SolutionIdx+1;
        t = Time;
        PrctDone = (double)SolutionIdx/NumberOfSaveCycles;
    }
    double TimeSpentStep=0;
    double TimeSpentPrepStep=0;
    double TimeCurrentPS=0;
    double TimeCurrentS=0;

    int nIterStep=0;
    double TimeLeft=10e20;
    double PrctTrig=2; // Triggering not implemented in this version.
    int RetVal=0;

    double NuOut=1; // not implemented in this version
    double RNu=2;  // not implemented in this version

    double Area0=0;
    for(size_t j=0;j<J-1;j++)
    {
        for(size_t i=0;i<I-1;i++)
        {
            Area0=Area0+Phi[j*I+i];
        }
    }
    // Ovo si kopirao zadnje!!!!
    // Save initial condition
    double Temp[2]={0,0};
    SaveState(Cluster,0,1,PrctDone,2592000,SaveFileName,0,I,J,0,VnsX,VnsY,Vx,Vy,Vx_1,Vy_1,Phi,Phi,C_RD,C_RT,C_G,C_Gc,P,0,0);
    SaveMatrix(SaveFileName,"SimulationTime",0,2,1,Temp);

    if(nTracersBulk+nTracersOut == 0)
    {
        // If no Tracers were initiated.
        for(size_t SaveCycle=SCStart; SaveCycle<=(size_t)NumberOfSaveCycles; SaveCycle++)
        {
            for(size_t DoubleStep=1; DoubleStep<=(size_t)NumberOfDoubleStep; DoubleStep++)
            {
                //Executing first step
                TimeCurrentPS=PrepStep(I,J,dx,dy,dt,eps,nu,CO,vBB,vBS,MaxIter,PTol,&nIterStep,Si0,kSi,kC,Beta,R_Max,Alpha,Area0,NuOut,RNu,
                                       Vx,Vy,Phi,C_RT,C_RD,C_G,C_Gc,P,
                                       gPhi,gXPhi,gYPhi,nX,nY,VnsX,VnsY,Div,Fx,Fy,K,UB,US,FxB,FyB,FxS,FyS,gXC_RT,gYC_RT,gXC_RD,gYC_RD,gXC_G,gYC_G,gXC_Gc,gYC_Gc,LapPhi,LapUS,LapUB,LapC_RD,LapC_G,LapC_RT,LapC_Gc,RMaxRat,gXNu,gYNu);
                nIterStepVec[CurrentStep]=nIterStep;
                TimeCurrentS=Step(I,J,dx,dy,dt,eps,nu,cG,
                                  Vx,Vy,Phi,C_RT,C_RD,C_G,C_Gc,P,gPhi,gXPhi,gYPhi,nX,nY,Div,Fx,Fy,K,UB,US,FxB,FyB,FxS,FyS,gXC_RT,gYC_RT,gXC_RD,gYC_RD,gXC_G,gYC_G,gXC_Gc,gYC_Gc,LapPhi,LapUS,LapUB,LapC_RD,LapC_G,LapC_RT,LapC_Gc,RMaxRat,
                                  D_RD,D_RT,D_G,D_Gc,k1,k2,k3,k11,k12,
                                  Vx_1,Vy_1,Phi_1,C_RT_1,C_RD_1,C_G_1,C_Gc_1,VnsX_1,VnsY_1);
                TimeSpentStep=TimeSpentStep+TimeCurrentS;
                TimeSpentPrepStep=TimeSpentPrepStep+TimeCurrentPS;
                t=t+dt;
                CurrentStep=CurrentStep+1;
                //Executing second step
                TimeCurrentPS=PrepStep(I,J,dx,dy,dt,eps,nu,CO,vBB,vBS,MaxIter,PTol,&nIterStep,Si0,kSi,kC,Beta,R_Max,Alpha,Area0,NuOut,RNu,
                                       Vx_1,Vy_1,Phi_1,C_RT_1,C_RD_1,C_G_1,C_Gc_1,P,
                                       gPhi,gXPhi,gYPhi,nX,nY,VnsX_1,VnsY_1,Div,Fx,Fy,K,UB,US,FxB,FyB,FxS,FyS,gXC_RT,gYC_RT,gXC_RD,gYC_RD,gXC_G,gYC_G,gXC_Gc,gYC_Gc,LapPhi,LapUS,LapUB,LapC_RD,LapC_G,LapC_RT,LapC_Gc,RMaxRat,gXNu,gYNu);
                nIterStepVec[CurrentStep]=nIterStep;
                TimeCurrentS=Step(I,J,dx,dy,dt,eps,nu,cG,
                                  Vx_1,Vy_1,Phi_1,C_RT_1,C_RD_1,C_G_1,C_Gc_1,P,gPhi,gXPhi,gYPhi,nX,nY,Div,Fx,Fy,K,UB,US,FxB,FyB,FxS,FyS,gXC_RT,gYC_RT,gXC_RD,gYC_RD,gXC_G,gYC_G,gXC_Gc,gYC_Gc,LapPhi,LapUS,LapUB,LapC_RD,LapC_G,LapC_RT,LapC_Gc,RMaxRat,
                                  D_RD,D_RT,D_G,D_Gc,k1,k2,k3,k11,k12,
                                  Vx,Vy,Phi,C_RT,C_RD,C_G,C_Gc,VnsX,VnsY);
                TimeSpentStep=TimeSpentStep+TimeCurrentS;
                TimeSpentPrepStep=TimeSpentPrepStep+TimeCurrentPS;
                t=t+dt;
                CurrentStep=CurrentStep+1;
                // Calculating time variables
                PrctDone=(double) CurrentStep/(NumberOfSaveCycles*2*NumberOfDoubleStep);
                TimeLeft=(TimeSpentStep+TimeSpentPrepStep)*(1-PrctDone)/PrctDone;
            }
            // Save current state
            SaveState(Cluster,PrctSave,PrctTrig,PrctDone,TimeLeft,SaveFileName,SaveCycle,I,J,t,VnsX,VnsY,Vx,Vy,Vx_1,Vy_1,Phi,Phi_1,C_RD,C_RT,C_G,C_Gc,P,TimeSpentStep,TimeSpentPrepStep);
        }
    }
    else
    {
        // If Tracers were initiated.
        ALLOC_ARRAY(TracerBTempX,double,nTracersBulk,1); ALLOC_ARRAY(TracerBTempY,double,nTracersBulk,1);
        ALLOC_ARRAY(TracerOTempX,double,nTracersOut,1); ALLOC_ARRAY(TracerOTempY,double,nTracersOut,1);
        double TempT=0;
        for(size_t SaveCycle=SCStart; SaveCycle<=(size_t)NumberOfSaveCycles; SaveCycle++)
        {
            for(size_t DoubleStep=1; DoubleStep<=(size_t)NumberOfDoubleStep; DoubleStep++)
            {
                //Executing first step
                TimeCurrentPS=PrepStep(I,J,dx,dy,dt,eps,nu,CO,vBB,vBS,MaxIter,PTol,&nIterStep,Si0,kSi,kC,Beta,R_Max,Alpha,Area0,NuOut,RNu,
                                       Vx,Vy,Phi,C_RT,C_RD,C_G,C_Gc,P,
                                       gPhi,gXPhi,gYPhi,nX,nY,VnsX,VnsY,Div,Fx,Fy,K,UB,US,FxB,FyB,FxS,FyS,gXC_RT,gYC_RT,gXC_RD,gYC_RD,gXC_G,gYC_G,gXC_Gc,gYC_Gc,LapPhi,LapUS,LapUB,LapC_RD,LapC_G,LapC_RT,LapC_Gc,RMaxRat,gXNu,gYNu);
                nIterStepVec[CurrentStep]=nIterStep;
                TimeCurrentS=Step(I,J,dx,dy,dt,eps,nu,cG,
                                  Vx,Vy,Phi,C_RT,C_RD,C_G,C_Gc,P,gPhi,gXPhi,gYPhi,nX,nY,Div,Fx,Fy,K,UB,US,FxB,FyB,FxS,FyS,gXC_RT,gYC_RT,gXC_RD,gYC_RD,gXC_G,gYC_G,gXC_Gc,gYC_Gc,LapPhi,LapUS,LapUB,LapC_RD,LapC_G,LapC_RT,LapC_Gc,RMaxRat,
                                  D_RD,D_RT,D_G,D_Gc,k1,k2,k3,k11,k12,
                                  Vx_1,Vy_1,Phi_1,C_RT_1,C_RD_1,C_G_1,C_Gc_1,VnsX_1,VnsY_1);
                TimeSpentStep=TimeSpentStep+TimeCurrentS;
                TimeSpentPrepStep=TimeSpentPrepStep+TimeCurrentPS;
                t=t+dt;
                TempT=t;
                Trace(I,J,nTracersBulk,TracerPositionBx,TracerPositionBy,X,Y,dx,dy,dt,VnsX_1,VnsY_1);
                memcpy(TracerBTempX, TracerPositionBx, nTracersBulk * sizeof(double)); memcpy(TracerBTempY, TracerPositionBy, nTracersBulk * sizeof(double));
                Trace(I,J,nTracersOut,TracerPositionOx,TracerPositionOy,X,Y,dx,dy,dt,VnsX_1,VnsY_1);
                memcpy(TracerOTempX, TracerPositionOx, nTracersOut * sizeof(double)); memcpy(TracerOTempY, TracerPositionOy, nTracersOut * sizeof(double));
                CurrentStep=CurrentStep+1;
                //Executing second step
                TimeCurrentPS=PrepStep(I,J,dx,dy,dt,eps,nu,CO,vBB,vBS,MaxIter,PTol,&nIterStep,Si0,kSi,kC,Beta,R_Max,Alpha,Area0,NuOut,RNu,
                                       Vx_1,Vy_1,Phi_1,C_RT_1,C_RD_1,C_G_1,C_Gc_1,P,
                                       gPhi,gXPhi,gYPhi,nX,nY,VnsX_1,VnsY_1,Div,Fx,Fy,K,UB,US,FxB,FyB,FxS,FyS,gXC_RT,gYC_RT,gXC_RD,gYC_RD,gXC_G,gYC_G,gXC_Gc,gYC_Gc,LapPhi,LapUS,LapUB,LapC_RD,LapC_G,LapC_RT,LapC_Gc,RMaxRat,gXNu,gYNu);
                nIterStepVec[CurrentStep]=nIterStep;
                TimeCurrentS=Step(I,J,dx,dy,dt,eps,nu,cG,
                                  Vx_1,Vy_1,Phi_1,C_RT_1,C_RD_1,C_G_1,C_Gc_1,P,gPhi,gXPhi,gYPhi,nX,nY,Div,Fx,Fy,K,UB,US,FxB,FyB,FxS,FyS,gXC_RT,gYC_RT,gXC_RD,gYC_RD,gXC_G,gYC_G,gXC_Gc,gYC_Gc,LapPhi,LapUS,LapUB,LapC_RD,LapC_G,LapC_RT,LapC_Gc,RMaxRat,
                                  D_RD,D_RT,D_G,D_Gc,k1,k2,k3,k11,k12,
                                  Vx,Vy,Phi,C_RT,C_RD,C_G,C_Gc,VnsX,VnsY);
                TimeSpentStep=TimeSpentStep+TimeCurrentS;
                TimeSpentPrepStep=TimeSpentPrepStep+TimeCurrentPS;
                t=t+dt;
                Trace(I,J,nTracersBulk,TracerPositionBx,TracerPositionBy,X,Y,dx,dy,dt,VnsX,VnsY);
                Trace(I,J,nTracersOut,TracerPositionOx,TracerPositionOy,X,Y,dx,dy,dt,VnsX,VnsY);
                CurrentStep=CurrentStep+1;

                PrctDone=(double) CurrentStep/(NumberOfSaveCycles*2*NumberOfDoubleStep);
                TimeLeft=(TimeSpentStep+TimeSpentPrepStep)*(1-PrctDone)/PrctDone;
            }
            // Save current state
            SaveState(Cluster,PrctSave,PrctTrig,PrctDone,TimeLeft,SaveFileName,SaveCycle,I,J,t,VnsX,VnsY,Vx,Vy,Vx_1,Vy_1,Phi,Phi_1,C_RD,C_RT,C_G,C_Gc,P,TimeSpentStep,TimeSpentPrepStep);
            RetVal=SaveTracers(nTracersBulk,TracersBulkFileNames,TracerBTempX,TracerBTempY,TempT);
            if(RetVal==-1)
            {
                // Needed for cleaning up if there was an error opening Tracer files.
                free(VnsX); free(VnsY); free(VnsX_1); free(VnsY_1);
                free(Vx_1); free(Vy_1); free(Div); free(Phi_1);
                free(C_RT_1); free(C_RD_1); free(C_G_1); free(C_Gc_1);
                free(gPhi); free(gXPhi); free(gYPhi);
                free(nX); free(nY); free(Fx); free(Fy);
                free(K); free(UB); free(US);
                free(FxB); free(FyB); free(FxS); free(FyS);
                free(gXC_RT); free(gYC_RT); free(gXC_RD); free(gYC_RD);
                free(gXC_G); free(gYC_G); free(gXC_Gc); free(gYC_Gc);
                free(LapPhi); free(LapUB); free(LapUS);
                free(LapC_RD); free(LapC_RT); free(LapC_G); free(LapC_Gc);
                free(RMaxRat); free(gXNu); free(gYNu);
                free(TracerBTempX);
                free(TracerBTempY);
                free(TracerOTempX);
                free(TracerOTempY);
                return -1;
            }
            RetVal=SaveTracers(nTracersBulk,TracersBulkFileNames,TracerPositionBx,TracerPositionBy,t);
            if(RetVal==-1)
            {
                // Needed for cleaning up if there was an error opening Tracer files.
                free(VnsX); free(VnsY); free(VnsX_1); free(VnsY_1);
                free(Vx_1); free(Vy_1); free(Div); free(Phi_1);
                free(C_RT_1); free(C_RD_1); free(C_G_1); free(C_Gc_1);
                free(gPhi); free(gXPhi); free(gYPhi);
                free(nX); free(nY); free(Fx); free(Fy);
                free(K); free(UB); free(US);
                free(FxB); free(FyB); free(FxS); free(FyS);
                free(gXC_RT); free(gYC_RT); free(gXC_RD); free(gYC_RD);
                free(gXC_G); free(gYC_G); free(gXC_Gc); free(gYC_Gc);
                free(LapPhi); free(LapUB); free(LapUS);
                free(LapC_RD); free(LapC_RT); free(LapC_G); free(LapC_Gc);
                free(RMaxRat); free(gXNu); free(gYNu);
                free(TracerBTempX);
                free(TracerBTempY);
                free(TracerOTempX);
                free(TracerOTempY);
                return -1;
            }
            RetVal=SaveTracers(nTracersOut,TracersOutFileNames,TracerOTempX,TracerOTempY,TempT);
            if(RetVal==-1)
            {
                // Needed for cleaning up if there was an error opening Tracer files.
                free(VnsX); free(VnsY); free(VnsX_1); free(VnsY_1);
                free(Vx_1); free(Vy_1); free(Div); free(Phi_1);
                free(C_RT_1); free(C_RD_1); free(C_G_1); free(C_Gc_1);
                free(gPhi); free(gXPhi); free(gYPhi);
                free(nX); free(nY); free(Fx); free(Fy);
                free(K); free(UB); free(US);
                free(FxB); free(FyB); free(FxS); free(FyS);
                free(gXC_RT); free(gYC_RT); free(gXC_RD); free(gYC_RD);
                free(gXC_G); free(gYC_G); free(gXC_Gc); free(gYC_Gc);
                free(LapPhi); free(LapUB); free(LapUS);
                free(LapC_RD); free(LapC_RT); free(LapC_G); free(LapC_Gc);
                free(RMaxRat); free(gXNu); free(gYNu);
                free(TracerBTempX);
                free(TracerBTempY);
                free(TracerOTempX);
                free(TracerOTempY);
                return -1;
            }
            RetVal=SaveTracers(nTracersOut,TracersOutFileNames,TracerPositionOx,TracerPositionOy,t);
            if(RetVal==-1)
            {
                // Needed for cleaning up if there was an error opening Tracer files.
                free(VnsX); free(VnsY); free(VnsX_1); free(VnsY_1);
                free(Vx_1); free(Vy_1); free(Div); free(Phi_1);
                free(C_RT_1); free(C_RD_1); free(C_G_1); free(C_Gc_1);
                free(gPhi); free(gXPhi); free(gYPhi);
                free(nX); free(nY); free(Fx); free(Fy);
                free(K); free(UB); free(US);
                free(FxB); free(FyB); free(FxS); free(FyS);
                free(gXC_RT); free(gYC_RT); free(gXC_RD); free(gYC_RD);
                free(gXC_G); free(gYC_G); free(gXC_Gc); free(gYC_Gc);
                free(LapPhi); free(LapUB); free(LapUS);
                free(LapC_RD); free(LapC_RT); free(LapC_G); free(LapC_Gc);
                free(RMaxRat); free(gXNu); free(gYNu);
                free(TracerBTempX);
                free(TracerBTempY);
                free(TracerOTempX);
                free(TracerOTempY);
                return -1;
            }
        }
        // Cleaning up supplementary Tracer positions arrays
        free(TracerBTempX);
        free(TracerBTempY);
        free(TracerOTempX);
        free(TracerOTempY);
    }
    // Calculation of time needed for whole simulation.
    TimeEnd = clock();
    TimeSpent = ((double) (TimeEnd - TimeStart)) / CLOCKS_PER_SEC;
    // Cleaning up...
    free(VnsX); free(VnsY); free(VnsX_1); free(VnsY_1);
    free(Vx_1); free(Vy_1); free(Div); free(Phi_1);
    free(C_RT_1); free(C_RD_1); free(C_G_1); free(C_Gc_1);
    free(gPhi); free(gXPhi); free(gYPhi);
    free(nX); free(nY); free(Fx); free(Fy);
    free(K); free(UB); free(US);
    free(FxB); free(FyB); free(FxS); free(FyS);
    free(gXC_RT); free(gYC_RT); free(gXC_RD); free(gYC_RD);
    free(gXC_G); free(gYC_G); free(gXC_Gc); free(gYC_Gc);
    free(LapPhi); free(LapUB); free(LapUS);
    free(LapC_RD); free(LapC_RT); free(LapC_G); free(LapC_Gc);
    free(RMaxRat); free(gXNu); free(gYNu);
    return TimeSpent;
}
