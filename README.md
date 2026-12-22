# Lid-Driven Cavity Flow Solver

A two-dimensional computational fluid dynamics (CFD) solver for the **lid-driven cavity flow** problem. The flow is computed in a square cavity using the vorticity–streamfunction formulation of the incompressible Navier–Stokes equations.

The numerical solver is written in C++ and uses [PETSc](https://petsc.org/) for distributed grid management and nonlinear equation solving. A MATLAB script (`anim.m`) converts saved solution states into PNG images for visualisation.

## Problem description

The computational domain is the unit square:

`(x, y) ∈ [0, 1] × [0, 1]`.

The fluid is driven by the upper wall, which moves horizontally with unit velocity. The other three walls are stationary. The default Reynolds number is \(Re=10\,000\).

This is a standard CFD benchmark used to study recirculating flow and to assess numerical methods for the incompressible Navier–Stokes equations.

## Simulation result

![Lid-driven cavity flow simulation](lid-driven-cavity.gif)

## Numerical formulation

The solver uses the vorticity–streamfunction formulation. The two unknown fields are:

- \(\omega\): the scalar vorticity;
- \(\psi\): the streamfunction.

The velocity components are recovered from the streamfunction:

- `u = ∂ψ/∂y`
- `v = -∂ψ/∂x`

The governing equations are

```text
∂ω/∂t - (1/Re) ∇²ω
       + (∂ψ/∂y)(∂ω/∂x) - (∂ψ/∂x)(∂ω/∂y) = 0

∇²ψ = -ω
```

Spatial derivatives are approximated with finite differences on a structured Cartesian grid. The vorticity transport equation is advanced implicitly in time using a backward-Euler-type residual. At each time step, PETSc's SNES nonlinear solver solves the coupled discrete system for vorticity and streamfunction.

Wall vorticity is imposed through finite-difference boundary relations. The moving-lid condition is \(u=1\); the stationary walls have zero tangential velocity. The streamfunction is set to zero on the cavity walls through the boundary residuals.

## Repository contents

| File | Description |
|---|---|
| `main.cpp` | PETSc-based C++ solver. Advances the solution and periodically writes states in MATLAB-compatible ASCII format. |
| `anim.m` | MATLAB script that reads the saved states and generates vorticity contour images (`img*.png`). |

The solver writes files named `save<step>.m` in the output directory, which defaults to `frames/`. Each saved vector contains two degrees of freedom per grid point: vorticity followed by streamfunction.

## Requirements

- A C++ compiler;
- [PETSc](https://petsc.org/) built with the required matrix-free SNES/DMDA functionality;
- MATLAB to run `anim.m` (tested with Octave).

The build command below assumes that PETSc provides a `pkg-config` file named `PETSc` and that the compiler wrapper is available as `mpicxx`. Adjust it to match your PETSc installation if necessary.

## Build

```bash
mpicxx $(pkg-config --cflags PETSc) main.cpp -o cavity $(pkg-config --libs PETSc)
```

## Run

The grid dimensions must be provided explicitly, either with `-M` and `-N`, or with `-dx`. The domain remains fixed to `[0, 1] × [0, 1]`.

For example, to run on a \(101\times101\) grid:

```bash
./cavity -M 101 -N 101
```

Alternatively, specify a target grid spacing:

```bash
./cavity -dx 0.01
```

`-dx` creates a square grid. The number of intervals is rounded up to cover the unit domain, and the actual spacing is then adjusted accordingly.

### Available solver options

| Option | Meaning | Default |
|---|---|---:|
| `-M` | Number of grid points in the x direction | `1` (must be set unless `-dx` is used) |
| `-N` | Number of grid points in the y direction | `1` (must be set unless `-dx` is used) |
| `-dx` | Target spacing; overrides `-M` and `-N` and creates a square grid | Not set |
| `-dt` | Time step | `0.001` |
| `-Re` | Reynolds number | `10000` |
| `-nsteps` | Number of time steps | `100 / dt` |
| `-fps_delay` | Save one solution state every this many time steps | `200` |
| `-frame_dir` | Directory in which solution states are saved | `frames` |

PETSc options can also be passed on the command line to configure SNES and the DMDA grid.

For example, a shorter run with a custom output directory:

```bash
./cavity -M 101 -N 101 -Re 1000 -dt 0.001 \
    -nsteps 10000 -fps_delay 100 -frame_dir frames
```

The program prints the current iteration and stops the time loop if SNES reports a divergence.

## Generate visualisation frames

`anim.m` reads the `save*.m` files in its **current working directory**. Run it from the directory containing those files.

For a run using `-M 101 -N 101`, the grid spacing is `dx = dy = 0.01`. Set the `DX` and `DT` environment variables before launching MATLAB:

```bash
cd frames
DX=0.01 DT=0.001 matlab -batch "run('../anim.m')"
```

The script generates files named `img00001.png`, `img00002.png`, and so on. Each image shows a filled contour plot of the vorticity field \(\omega\).

If the solver was run with explicit dimensions rather than `-dx`, `anim.m` needs both `M` and `N`:

```bash
cd frames
M=101 N=101 DT=0.001 matlab -batch "run('../anim.m')"
```

When `DX` is supplied, the script derives the grid dimensions from it. Its value must be consistent with the grid used by the solver. `DT` must match the solver time step so that the image timestamps are correct.

## Notes and limitations

- The default final simulation time is \(T=100\), since the default number of steps is computed as \(T/dt\). Use `-nsteps` to choose a different run length.
- Solution files are written only every `-fps_delay` steps. The number of generated images therefore depends on both `-nsteps` and `-fps_delay`.
- The animation script plots vorticity only; it does not plot the velocity field or streamlines.
- The implementation is a compact numerical project, not a validated reference solver. Results should be checked for grid and time-step convergence before being used for quantitative comparisons, particularly at high Reynolds numbers.


