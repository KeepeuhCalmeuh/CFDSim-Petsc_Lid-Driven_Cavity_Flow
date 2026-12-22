#include <petsc.h>
#include <sys/stat.h>
#include <cmath>

typedef struct {
    PetscScalar Re;
    PetscScalar dt;
    PetscReal dx;
    PetscReal dy;
    Vec omega_old;
} CFDParameter;

PetscErrorCode CFDFunction(SNES snes, Vec x, Vec f, void *ctx) {
    CFDParameter *p = (CFDParameter*)ctx;
    DM da;
    Vec xlocal;
    PetscScalar ***u, ***ff, ***uold;
    PetscInt xs, ys, xm, ym, mx, my;

    PetscFunctionBeginUser;
    PetscCall(SNESGetDM(snes, &da));
    PetscCall(DMGetLocalVector(da, &xlocal));
    PetscCall(DMGlobalToLocalBegin(da, x, INSERT_VALUES, xlocal));
    PetscCall(DMGlobalToLocalEnd(da, x, INSERT_VALUES, xlocal));

    PetscCall(DMDAVecGetArrayDOF(da, xlocal, &u));
    PetscCall(DMDAVecGetArrayDOF(da, f, &ff));
    PetscCall(DMDAVecGetArrayDOFRead(da, p->omega_old, &uold));
    PetscCall(DMDAGetCorners(da, &xs, &ys, NULL, &xm, &ym, NULL));
    PetscCall(DMDAGetInfo(da, NULL, &mx, &my, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL));

    PetscReal dx = p->dx;
    PetscReal dy = p->dy;

    for (PetscInt j=ys; j<ys+ym; ++j) {
        for (PetscInt i=xs; i<xs+xm; ++i) {
            if (j==my-1) {            /* couvercle, U = 1 */
                ff[j][i][0] = u[j][i][0] + 2*u[j-1][i][1]/(dy*dy) + 2.0/dy;
                ff[j][i][1] = u[j][i][1];
            } else if (j==0) {        /* fond */
                ff[j][i][0] = u[j][i][0] + 2*u[j+1][i][1]/(dy*dy);
                ff[j][i][1] = u[j][i][1];
            } else if (i==0) {        /* paroi gauche */
                ff[j][i][0] = u[j][i][0] + 2*u[j][i+1][1]/(dx*dx);
                ff[j][i][1] = u[j][i][1];
            } else if (i==mx-1) {     /* paroi droite */
                ff[j][i][0] = u[j][i][0] + 2*u[j][i-1][1]/(dx*dx);
                ff[j][i][1] = u[j][i][1];
            } else {
                PetscScalar lapw = (u[j-1][i][0]-2*u[j][i][0]+u[j+1][i][0])/dy/dy
                                 + (u[j][i-1][0]-2*u[j][i][0]+u[j][i+1][0])/dx/dx;
                PetscScalar lapp = (u[j-1][i][1]-2*u[j][i][1]+u[j+1][i][1])/dy/dy
                                 + (u[j][i-1][1]-2*u[j][i][1]+u[j][i+1][1])/dx/dx;
                PetscScalar dpx = (u[j][i+1][1]-u[j][i-1][1])/(2*dx);
                PetscScalar dpy = (u[j+1][i][1]-u[j-1][i][1])/(2*dy);
                PetscScalar dwx = (u[j][i+1][0]-u[j][i-1][0])/(2*dx);
                PetscScalar dwy = (u[j+1][i][0]-u[j-1][i][0])/(2*dy);

                ff[j][i][0] = (u[j][i][0] - uold[j][i][0])
                            - p->dt/p->Re*lapw
                            - p->dt*(dpx*dwy-dpy*dwx);
                ff[j][i][1] = lapp + u[j][i][0];
            }
        }
    }

    PetscCall(DMDAVecRestoreArrayDOFRead(da, p->omega_old, &uold));
    PetscCall(DMDAVecRestoreArrayDOF(da, f, &ff));
    PetscCall(DMDAVecRestoreArrayDOF(da, xlocal, &u));
    PetscCall(DMRestoreLocalVector(da, &xlocal));
    PetscFunctionReturn(PETSC_SUCCESS);
}

int main(int argc, char **argv) {
    DM    da;
    SNES  snes;
    Vec   x;

    int T = 100;
    CFDParameter p;
    PetscReal dt = 0.001, Re = 10000;
    PetscInt  M = 1, N = 1;

    PetscInitialize(&argc, &argv, (char*)0, NULL);

    /* Options : finesse du maillage et paramètres physiques.
       Le domaine reste fixé à [0,1] x [0,1]. */
    PetscCall(PetscOptionsGetInt(NULL, NULL, "-M", &M, NULL));
    PetscCall(PetscOptionsGetInt(NULL, NULL, "-N", &N, NULL));
    PetscCall(PetscOptionsGetReal(NULL, NULL, "-dt", &dt, NULL));
    PetscCall(PetscOptionsGetReal(NULL, NULL, "-Re", &Re, NULL));

    PetscReal dx_option = 0.0;
    PetscBool dx_set = PETSC_FALSE;
    PetscCall(PetscOptionsGetReal(NULL, NULL, "-dx", &dx_option, &dx_set));
    if (dx_set) {
        if (dx_option <= 0.0 || dx_option > 1.0) {
            PetscCall(PetscPrintf(PETSC_COMM_WORLD, "Erreur : -dx doit etre strictement positif et <= 1.0\n"));
            PetscCall(PetscFinalize());
            return 1;
        }

        /* dx impose un maillage carré : nombre d'intervalles = ceil(1/dx). */
        PetscInt intervals = (PetscInt)std::ceil(1.0/dx_option);
        M = intervals + 1;
        N = M;
    }

    if (M < 2 || N < 2) {
        PetscCall(PetscPrintf(PETSC_COMM_WORLD, "Erreur : -M et -N doivent etre >= 2\n"));
        PetscCall(PetscFinalize());
        return 1;
    }

    p.dt = dt;
    p.Re = Re;

    PetscCall(DMDACreate2d(PETSC_COMM_WORLD, DM_BOUNDARY_NONE, DM_BOUNDARY_NONE, DMDA_STENCIL_BOX,
                           M, N, PETSC_DECIDE, PETSC_DECIDE, 2, 1, NULL, NULL, &da));
    PetscCall(DMSetFromOptions(da));   /* permet aussi -da_grid_x / -da_grid_y */
    PetscCall(DMSetUp(da));

    PetscInt mx, my;
    PetscCall(DMDAGetInfo(da, NULL, &mx, &my, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL));
    if (mx < 2 || my < 2) {
        PetscCall(PetscPrintf(PETSC_COMM_WORLD, "Erreur : le maillage doit contenir au moins 2 points par direction\n"));
        PetscCall(PetscFinalize());
        return 1;
    }
    p.dx = 1.0/(PetscReal)(mx-1);  /* domaine fixe : longueur 1 */
    p.dy = 1.0/(PetscReal)(my-1);  /* domaine fixe : hauteur 1 */
    PetscPrintf(PETSC_COMM_WORLD, "Domaine fixe [0,1]x[0,1] : M=%d, N=%d, dx=%g, dy=%g\n",
                (int)mx, (int)my, (double)p.dx, (double)p.dy);

    PetscCall(DMCreateGlobalVector(da, &(p.omega_old)));
    PetscCall(VecSet(p.omega_old, 0.));

    PetscCall(SNESCreate(PETSC_COMM_WORLD, &snes));
    PetscCall(SNESSetDM(snes, da));
    PetscCall(SNESSetFunction(snes, NULL, CFDFunction, &p));
    PetscCall(SNESSetFromOptions(snes));

    PetscCall(DMCreateGlobalVector(da, &x));
    PetscCall(VecSet(x, 0.));

    PetscInt fps_delay = 200;
    PetscInt nsteps = (PetscInt)(T/p.dt);
    PetscCall(PetscOptionsGetInt(NULL, NULL, "-nsteps", &nsteps, NULL));
    PetscCall(PetscOptionsGetInt(NULL, NULL, "-fps_delay", &fps_delay, NULL));

    char frame_dir[PETSC_MAX_PATH_LEN] = "frames";
    PetscCall(PetscOptionsGetString(NULL, NULL, "-frame_dir", frame_dir, sizeof(frame_dir), NULL));
    mkdir(frame_dir, 0777);

    for (PetscInt it = 0; it < nsteps; it++) {
        PetscCall(SNESSolve(snes, NULL, x));

        SNESConvergedReason reason;
        PetscCall(SNESGetConvergedReason(snes, &reason));
        if (reason < 0) {
            PetscPrintf(PETSC_COMM_WORLD, "SNES a diverge au pas %d (raison %d)\n", (int)it+1, (int)reason);
            break;
        }

        PetscCall(VecCopy(x, p.omega_old));
        PetscPrintf(PETSC_COMM_WORLD, "iteration %d / %d\n", (int)it+1, (int)nsteps);
        if (it % fps_delay == fps_delay-1) {
            // PetscPrintf(PETSC_COMM_WORLD, "iteration %d / %d\n", (int)it+1, (int)nsteps);

            char filename[PETSC_MAX_PATH_LEN];
            PetscSNPrintf(filename, sizeof(filename), "%s/save%d.m", frame_dir, (int)it+1);
            PetscViewer viewer;
            PetscCall(PetscViewerASCIIOpen(PETSC_COMM_WORLD, filename, &viewer));
            PetscCall(PetscViewerPushFormat(viewer, PETSC_VIEWER_ASCII_MATLAB));
            PetscCall(PetscObjectSetName((PetscObject)x, "X"));
            PetscCall(VecView(x, viewer));
            PetscCall(PetscViewerPopFormat(viewer));
            PetscCall(PetscViewerDestroy(&viewer));
        }
    }
    double nb_img = (double)nsteps/fps_delay;
    PetscPrintf(PETSC_COMM_WORLD, "nombre d'image: %f\nfps: %f\n", nb_img, nb_img/T);

    PetscCall(VecDestroy(&p.omega_old));
    PetscCall(VecDestroy(&x));
    PetscCall(SNESDestroy(&snes));
    PetscCall(DMDestroy(&da));

    PetscFinalize();
    return 0;
}