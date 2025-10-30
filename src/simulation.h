/* SPDX-License-Identifier: MIT */
/* Copyright (c) 2023–2025 Blaž Ivšić */
/**
 * @file simulation.h
 * @brief Public API for running a single simulation instance.
 *
 * This header declares the top-level simulation routine.
 * See README and docs for parameter semantics and I/O formats.
 */

#ifndef SIMULATION_H
#define SIMULATION_H

#include <stddef.h> /* for size_t */

#ifdef __cplusplus
extern "C" {
#endif

double simulation(int SolutionIdx, double Time, int Cluster, const char *SaveFileName, int NumberOfSaveCycles, int NumberOfDoubleStep, double PrctSave,
                  int nTracersBulk, int nTracersOut, double *TracerPositionBx, double *TracerPositionBy, double *TracerPositionOx, double *TracerPositionOy, char TracersBulkFileNames[][100], char TracersOutFileNames[][100],
                  size_t I, size_t J, double dx, double dy, double dt, double eps, double nu, double cG,
                  double CO, double vBB, double vBS, int MaxIter, double PTol, int *nIterStepVec,
                  double Si0, double kSi, double kC, double Beta, double Alpha,
                  double D_RD, double D_RT, double D_G, double D_Gc, double k1, double k2, double k3, double k11, double k12, double R_Max,
                  double *P, double *Vx, double *Vy, double *Phi, double *C_RT, double *C_RD, double *C_G, double *C_Gc, double *X, double *Y);



#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* SIMULATION_H */