#!/usr/bin/env python3
"""Generate publication-quality figures from C++ DOLFINx exports only."""

from __future__ import annotations

import argparse
import os
from dataclasses import dataclass
from pathlib import Path

os.environ.setdefault("MPLBACKEND", "Agg")
os.environ.setdefault("MPLCONFIGDIR", "/tmp/poisson-fem-matplotlib")

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np
from matplotlib.colors import Normalize
from matplotlib.patches import Circle, Wedge


LEVELS = ("h020", "h010", "h005", "h0025")
LEVEL_LABELS = {"h020": "h = 0.20", "h010": "h = 0.10",
                "h005": "h = 0.05", "h0025": "h = 0.025"}
SOLUTION_CMAP = "viridis"
ERROR_CMAP = "magma"


def level_label(level: str) -> str:
    if level in LEVEL_LABELS:
        return LEVEL_LABELS[level]
    encoded = level[1:] if level.startswith("h") else level
    return f"h = {encoded.replace('p', '.')}"


@dataclass(frozen=True)
class ExportedData:
    level: str
    coordinates: np.ndarray
    triangles: np.ndarray
    numerical: np.ndarray
    exact_p1: np.ndarray
    absolute_error: np.ndarray
    signed_error: np.ndarray
    profile: np.ndarray

    @property
    def triangulation(self) -> mtri.Triangulation:
        # Supplying triangles is essential: automatic Delaunay triangulation
        # would connect nodes across the central hole.
        return mtri.Triangulation(
            self.coordinates[:, 0], self.coordinates[:, 1], self.triangles
        )


def configure_style() -> None:
    plt.rcParams.update({
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
        "font.family": "DejaVu Sans",
        "font.size": 10.5,
        "axes.titlesize": 12,
        "axes.labelsize": 11,
        "legend.fontsize": 9.5,
        "mathtext.fontset": "stix",
        "axes.grid": False,
        "axes.linewidth": 0.8,
        "xtick.direction": "in",
        "ytick.direction": "in",
    })


def load_level(project_root: Path, level: str) -> ExportedData:
    h5_path = project_root / "results" / "visualization" / level / "poisson_fields.h5"
    csv_path = project_root / "results" / "profiles" / f"profile_{level}.csv"
    if not h5_path.is_file() or not csv_path.is_file():
        raise FileNotFoundError(
            f"Missing C++ exports for {level}: run scripts/export_results.sh {level}"
        )

    with h5py.File(h5_path, "r") as source:
        coordinates = np.asarray(source["/Mesh/annulus/geometry"], dtype=float)
        triangles = np.asarray(source["/Mesh/annulus/topology"], dtype=np.int64)
        numerical = np.asarray(source["/Function/u_numerical/0"], dtype=float).ravel()
        exact_p1 = np.asarray(source["/Function/u_exact/0"], dtype=float).ravel()
        absolute_error = np.asarray(
            source["/Function/absolute_error/0"], dtype=float
        ).ravel()
        signed_error = np.asarray(
            source["/Function/signed_error/0"], dtype=float
        ).ravel()
    profile = np.genfromtxt(csv_path, delimiter=",", names=True, dtype=float)
    data = ExportedData(level, coordinates, triangles, numerical, exact_p1,
                        absolute_error, signed_error, profile)
    validate_export(data)
    return data


def cross_2d(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]


def origin_in_triangles(points: np.ndarray) -> np.ndarray:
    """Return a mask for triangles containing the origin."""
    a, b, c = points[:, 0], points[:, 1], points[:, 2]
    cross_ab = cross_2d(b - a, -a)
    cross_bc = cross_2d(c - b, -b)
    cross_ca = cross_2d(a - c, -c)
    return ((cross_ab >= 0) & (cross_bc >= 0) & (cross_ca >= 0)) | (
        (cross_ab <= 0) & (cross_bc <= 0) & (cross_ca <= 0)
    )


def validate_export(data: ExportedData) -> None:
    npoints = len(data.coordinates)
    if data.coordinates.ndim != 2 or data.coordinates.shape[1] != 2:
        raise ValueError(f"{data.level}: expected two-dimensional coordinates")
    if data.triangles.ndim != 2 or data.triangles.shape[1] != 3:
        raise ValueError(f"{data.level}: expected triangular connectivity")
    if np.min(data.triangles) < 0 or np.max(data.triangles) >= npoints:
        raise ValueError(f"{data.level}: invalid connectivity indices")
    for name, values in (("u_numerical", data.numerical),
                         ("u_exact", data.exact_p1),
                         ("absolute_error", data.absolute_error),
                         ("signed_error", data.signed_error)):
        if len(values) != npoints or not np.all(np.isfinite(values)):
            raise ValueError(f"{data.level}: invalid field {name}")
    if not np.allclose(data.signed_error, data.exact_p1 - data.numerical,
                       rtol=2e-13, atol=2e-14):
        raise ValueError(f"{data.level}: inconsistent signed error")
    if not np.allclose(data.absolute_error, np.abs(data.signed_error),
                       rtol=2e-13, atol=2e-14):
        raise ValueError(f"{data.level}: inconsistent absolute error")

    triangle_points = data.coordinates[data.triangles]
    twice_area = cross_2d(triangle_points[:, 1] - triangle_points[:, 0],
                          triangle_points[:, 2] - triangle_points[:, 0])
    if np.any(np.abs(twice_area) <= 1e-14):
        raise ValueError(f"{data.level}: degenerate triangle")
    if np.any(origin_in_triangles(triangle_points)):
        raise ValueError(f"{data.level}: a triangle covers the central hole")


def save_figure(fig: plt.Figure, output_stem: Path, dpi: int) -> None:
    output_stem.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_stem.with_suffix(".png"), dpi=dpi, bbox_inches="tight")
    fig.savefig(output_stem.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)


def equal_xy(ax: plt.Axes) -> None:
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlim(-1.06, 1.06)
    ax.set_ylim(-1.06, 1.06)
    ax.set_xlabel(r"$x$")
    ax.set_ylabel(r"$y$")


def plot_domain(output_root: Path, dpi: int) -> None:
    fig, ax = plt.subplots(figsize=(6.2, 6.0), constrained_layout=True)
    ax.add_patch(Wedge((0, 0), 1.0, 0, 360, width=0.5,
                       facecolor="#dbeafe", edgecolor="#1d4ed8", lw=1.5))
    ax.add_patch(Circle((0, 0), 0.5, facecolor="white",
                        edgecolor="#b91c1c", lw=1.5))
    ax.plot([0, 1], [0, 0], color="#1d4ed8", lw=1.2)
    ax.plot([0, 0.5], [0, 0], color="#b91c1c", lw=1.2)
    ax.text(0.72, 0.04, r"$R_o=1$", color="#1d4ed8")
    ax.text(0.19, -0.10, r"$R_i=0.5$", color="#b91c1c")
    ax.text(0, 0, "Central hole", ha="center", va="center")
    equal_xy(ax)
    ax.set_title(r"Annular domain $\Omega=\{(x,y):1/4<x^2+y^2<1\}$")
    save_figure(fig, output_root / "geometry" / "annular_domain", dpi)


def plot_mesh(data: ExportedData, output_root: Path, dpi: int) -> None:
    fig, ax = plt.subplots(figsize=(6.2, 6.0), constrained_layout=True)
    ax.triplot(data.triangulation, color="#1f2937", lw=0.32)
    equal_xy(ax)
    ax.set_title(f"Triangular mesh ({level_label(data.level)})\n"
                 f"{len(data.coordinates)} vertices, {len(data.triangles)} triangles")
    save_figure(fig, output_root / data.level / "mesh", dpi)


def plot_mesh_comparison(all_data: list[ExportedData], output_root: Path,
                         dpi: int) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 9.5), constrained_layout=True)
    for ax, data in zip(axes.flat, all_data, strict=True):
        ax.triplot(data.triangulation, color="#1f2937", lw=0.24)
        equal_xy(ax)
        ax.set_title(f"{level_label(data.level)} — {len(data.triangles)} triangles")
    fig.suptitle("Comparison of annular mesh refinements", fontsize=14)
    save_figure(fig, output_root / "meshes" / "mesh_refinement_comparison", dpi)


def color_2d(data: ExportedData, values: np.ndarray, title: str,
             colorbar_label: str, cmap: str, norm: Normalize,
             output_stem: Path, dpi: int) -> None:
    fig, ax = plt.subplots(figsize=(7.0, 5.9), constrained_layout=True)
    image = ax.tripcolor(data.triangulation, values, shading="gouraud",
                         cmap=cmap, norm=norm)
    equal_xy(ax)
    ax.set_title(title)
    fig.colorbar(image, ax=ax, shrink=0.88, label=colorbar_label)
    save_figure(fig, output_stem, dpi)


def compare_2d(data: ExportedData, solution_norm: Normalize,
               output_stem: Path, dpi: int) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 5.2), constrained_layout=True,
                             sharex=True, sharey=True)
    images = []
    for ax, values, title in (
        (axes[0], data.numerical, r"Numerical solution $u_h$"),
        (axes[1], data.exact_p1, r"Nodal P1 interpolant $I_hu$"),
    ):
        images.append(ax.tripcolor(data.triangulation, values, shading="gouraud",
                                   cmap=SOLUTION_CMAP, norm=solution_norm))
        equal_xy(ax)
        ax.set_title(title)
    fig.colorbar(images[0], ax=axes, shrink=0.84, label="Solution value")
    fig.suptitle(f"Numerical and exact nodal fields ({level_label(data.level)})")
    save_figure(fig, output_stem, dpi)


def surface_3d(data: ExportedData, values: np.ndarray, title: str,
               z_label: str, cmap: str, norm: Normalize,
               z_limits: tuple[float, float], output_stem: Path,
               dpi: int) -> None:
    fig = plt.figure(figsize=(8.2, 6.5), constrained_layout=True)
    ax = fig.add_subplot(111, projection="3d")
    surface = ax.plot_trisurf(data.triangulation, values, cmap=cmap, norm=norm,
                              linewidth=0.08, antialiased=True)
    ax.set_xlim(-1.06, 1.06)
    ax.set_ylim(-1.06, 1.06)
    ax.set_zlim(*z_limits)
    ax.set_xlabel(r"$x$")
    ax.set_ylabel(r"$y$")
    ax.set_zlabel(z_label)
    ax.set_box_aspect((1, 1, 0.55))
    ax.view_init(elev=28, azim=-58)
    ax.set_title(title)
    fig.colorbar(surface, ax=ax, shrink=0.68, pad=0.10, label=z_label)
    save_figure(fig, output_stem, dpi)


def plot_profile(data: ExportedData, output_stem: Path, dpi: int) -> None:
    profile = data.profile
    valid = np.isfinite(profile["u_numerical"])
    fig, (ax, error_ax) = plt.subplots(2, 1, figsize=(7.4, 7.0),
                                       sharex=True, constrained_layout=True,
                                       gridspec_kw={"height_ratios": (2.2, 1)})
    ax.plot(profile["r"][valid], profile["u_numerical"][valid],
            color="#0072B2", lw=2.1, label=r"Numerical $u_h(r,0)$")
    ax.plot(profile["r"], profile["u_exact"], color="#D55E00", lw=2.1,
            ls="--", label=r"Analytical $u(r)=(r^2-1/4)(1-r^2)$")
    ax.set_ylabel(r"$u(r)$")
    ax.legend(frameon=False)
    ax.grid(color="#dddddd", lw=0.6)
    ax.set_title(f"Radial profile comparison ({level_label(data.level)})")
    error_ax.plot(profile["r"][valid], profile["absolute_error"][valid],
                  color="#009E73", lw=1.8)
    error_ax.set_xlabel(r"Radius $r$ at $y=0$")
    error_ax.set_ylabel("Absolute error")
    error_ax.grid(color="#dddddd", lw=0.6)
    error_ax.set_xlim(0.5, 1.0)
    save_figure(fig, output_stem, dpi)


def convergence_axes(ax: plt.Axes, ylabel: str) -> None:
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"Maximum element size $h_{\max}$")
    ax.set_ylabel(ylabel)
    ax.grid(True, which="both", color="#dddddd", lw=0.65)
    ax.legend(frameon=False)


def plot_convergence(project_root: Path, output_root: Path, dpi: int) -> None:
    csv_path = project_root / "results" / "convergence" / "convergence.csv"
    if not csv_path.is_file():
        raise FileNotFoundError(
            "Missing C++ convergence results: run scripts/run.sh --convergence"
        )
    table = np.genfromtxt(csv_path, delimiter=",", names=True, dtype=None,
                          encoding="utf-8")
    h = np.asarray(table["h_max"], dtype=float)
    l2 = np.asarray(table["l2_error"], dtype=float)
    h1 = np.asarray(table["h1_error"], dtype=float)
    h1_semi = np.asarray(table["h1_seminorm_error"], dtype=float)
    geometry = np.asarray(table["area_error"], dtype=float)
    reference_h = h / h[-1]
    reference_first = h / h[0]

    fig, ax = plt.subplots(figsize=(6.8, 5.4), constrained_layout=True)
    ax.loglog(h, l2, "o-", color="#0072B2", lw=2.1, label=r"$L^2$ error")
    ax.loglog(h, l2[-1] * reference_h**2, "--", color="#555555", lw=1.6,
              label=r"Reference $O(h^2)$")
    convergence_axes(ax, r"$\|u-u_h\|_{L^2(\Omega_h)}$")
    ax.set_title(r"Convergence of the $L^2$ error")
    save_figure(fig, output_root / "convergence" / "l2_convergence", dpi)

    fig, ax = plt.subplots(figsize=(6.8, 5.4), constrained_layout=True)
    ax.loglog(h, h1, "s-", color="#D55E00", lw=2.1, label=r"$H^1$ error")
    ax.loglog(h, h1_semi, "o-", color="#CC79A7", lw=1.7,
              label=r"$H^1$ seminorm error")
    ax.loglog(h, h1[-1] * reference_h, "--", color="#555555", lw=1.6,
              label=r"Reference $O(h)$")
    convergence_axes(ax, "Error")
    ax.set_title(r"Convergence of the $H^1$ error")
    save_figure(fig, output_root / "convergence" / "h1_convergence", dpi)

    fig, ax = plt.subplots(figsize=(7.0, 5.5), constrained_layout=True)
    ax.loglog(h, l2, "o-", color="#0072B2", lw=2.1, label=r"$L^2$ error")
    ax.loglog(h, h1, "s-", color="#D55E00", lw=2.1, label=r"$H^1$ error")
    ax.loglog(h, l2[-1] * reference_h**2, "--", color="#0072B2", alpha=0.65,
              label=r"$O(h^2)$")
    ax.loglog(h, h1[-1] * reference_h, "--", color="#D55E00", alpha=0.65,
              label=r"$O(h)$")
    convergence_axes(ax, "Error")
    ax.set_title(r"Combined finite-element convergence")
    save_figure(fig, output_root / "convergence" / "combined_convergence", dpi)

    fig, ax = plt.subplots(figsize=(6.8, 5.4), constrained_layout=True)
    ax.loglog(h, geometry, "D-", color="#009E73", lw=2.1,
              label="Absolute area error")
    ax.loglog(h, geometry[0] * reference_first**2, "--", color="#555555",
              lw=1.6, label=r"Reference $O(h^2)$")
    convergence_axes(ax, r"$|\,|\Omega|-|\Omega_h|\,|$")
    ax.set_title("Convergence of the geometric area error")
    save_figure(fig, output_root / "convergence" / "area_convergence", dpi)


def generate_level_figures(data: ExportedData, output_root: Path, dpi: int,
                           solution_norm: Normalize, error_norm: Normalize) -> None:
    level_root = output_root / data.level
    label = level_label(data.level)
    color_2d(data, data.numerical, rf"Numerical P1 solution $u_h$ ({label})",
             r"$u_h$", SOLUTION_CMAP, solution_norm,
             level_root / "solution_numerical_2d", dpi)
    color_2d(data, data.exact_p1, rf"Nodal P1 interpolant $I_hu$ ({label})",
             r"$I_hu$", SOLUTION_CMAP, solution_norm,
             level_root / "solution_exact_p1_2d", dpi)
    compare_2d(data, solution_norm, level_root / "solution_comparison_2d", dpi)
    color_2d(data, data.absolute_error,
             rf"Interpolated nodal absolute error ({label})",
             r"$I_h|u-u_h|$", ERROR_CMAP, error_norm,
             level_root / "absolute_nodal_error_2d", dpi)

    solution_limits = (solution_norm.vmin, solution_norm.vmax)
    error_limits = (0.0, error_norm.vmax)
    surface_3d(data, data.numerical, rf"Numerical P1 solution $u_h$ ({label})",
               r"$u_h$", SOLUTION_CMAP, solution_norm, solution_limits,
               level_root / "solution_numerical_3d", dpi)
    surface_3d(data, data.exact_p1, rf"Nodal P1 interpolant $I_hu$ ({label})",
               r"$I_hu$", SOLUTION_CMAP, solution_norm, solution_limits,
               level_root / "solution_exact_p1_3d", dpi)
    surface_3d(data, data.absolute_error,
               rf"Interpolated nodal absolute error ({label})",
               r"$I_h|u-u_h|$", ERROR_CMAP, error_norm, error_limits,
               level_root / "absolute_nodal_error_3d", dpi)
    plot_profile(data, level_root / "radial_profile", dpi)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Generate Matplotlib figures from existing C++ exports."
    )
    parser.add_argument("--project-root", type=Path,
                        default=Path(__file__).resolve().parents[1])
    parser.add_argument("--levels", nargs="+",
                        default=list(LEVELS))
    parser.add_argument("--dpi", type=int, default=300)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if args.dpi < 300:
        raise ValueError("Academic output requires at least 300 DPI")
    project_root = args.project_root.resolve()
    output_root = project_root / "results" / "figures"
    configure_style()
    all_data = [load_level(project_root, level) for level in args.levels]

    solution_min = min(np.min(data.numerical) for data in all_data)
    solution_min = min(solution_min, *(np.min(data.exact_p1) for data in all_data))
    solution_max = max(np.max(data.numerical) for data in all_data)
    solution_max = max(solution_max, *(np.max(data.exact_p1) for data in all_data))
    error_max = max(np.max(data.absolute_error) for data in all_data)
    solution_norm = Normalize(vmin=float(solution_min), vmax=float(solution_max))
    error_norm = Normalize(vmin=0.0, vmax=float(error_max))

    plot_domain(output_root, args.dpi)
    for data in all_data:
        plot_mesh(data, output_root, args.dpi)
        generate_level_figures(data, output_root, args.dpi,
                               solution_norm, error_norm)
        print(f"{data.level}: {len(data.coordinates)} vertices, "
              f"{len(data.triangles)} triangles, central hole preserved")
    if len(all_data) == 4:
        plot_mesh_comparison(all_data, output_root, args.dpi)
    plot_convergence(project_root, output_root, args.dpi)
    print(f"Figures written to {output_root}")
    print("Source data: C++ XDMF/HDF5 fields and C++ radial-profile CSV files")


if __name__ == "__main__":
    main()
