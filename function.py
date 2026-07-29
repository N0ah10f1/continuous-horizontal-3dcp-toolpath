"""Common geometry, toolpath, and G-code utilities for the pipe examples."""

from pathlib import Path
import math

import numpy as np
from scipy.interpolate import splprep, splev


def layer_distance(layer_dis, theta):
    """Return the horizontal distance corresponding to a layer offset."""
    return layer_dis / math.tan(math.radians(theta))


def divide_line(start_point, end_point, segments):
    """Divide a straight 3-D line into equal segments."""
    if segments < 1:
        raise ValueError("segments must be at least 1.")

    start = np.asarray(start_point, dtype=float)
    end = np.asarray(end_point, dtype=float)

    return np.linspace(start, end, int(segments) + 1)


def layer_project(
    degree,
    point2,
    point3,
    point4,
    point5,
    point_c,
    start_point,
    height1,
    height2,
):
    """Project the shell geometry according to the support inclination."""

    angle = math.radians(degree)

    end_point = (
        start_point[0] - 3,
        start_point[1],
        start_point[2],
    )

    y3 = height1 / math.tan(angle) + point2[1]
    y4 = height1 / math.tan(angle) + point5[1]
    y_c = height2 / math.tan(angle) + point_c[1]

    projected_point3 = (
        point3[0],
        y3,
        point3[2],
    )

    projected_point4 = (
        point4[0],
        y4,
        point4[2],
    )

    projected_point_c = (
        point_c[0],
        y_c,
        point_c[2],
    )

    return (
        projected_point3,
        projected_point4,
        end_point,
        projected_point_c,
    )


def calculate_sqrt_chord_lengths(points):
    """Calculate normalized sqrt-chord-length parameters."""

    points = np.asarray(points, dtype=float)

    if points.ndim != 2 or points.shape[1] != 3:
        raise ValueError("points must have shape (M, 3).")

    differences = points[1:] - points[:-1]
    distances = np.linalg.norm(differences, axis=1)

    if np.any(distances <= 0):
        raise ValueError(
            "Consecutive control points must be different."
        )

    u = np.concatenate(
        ([0.0], np.cumsum(np.sqrt(distances)))
    )

    u /= u[-1]

    return u


def interpolated_Curve_arclength(
    start_point,
    middle_point,
    end_point,
    delta_min=5.0,
    delta_max=7.5,
    n_eval=1000,
    max_iter=100,
    smooth=0.0,
    verbose=False,
):
    """Fit a quadratic spline and discretize it by approximate arc length."""

    if delta_min <= 0 or delta_max < delta_min:
        raise ValueError(
            "Require 0 < delta_min <= delta_max."
        )

    control_points = np.asarray(
        [start_point, middle_point, end_point],
        dtype=float,
    )

    if control_points.shape != (3, 3):
        raise ValueError(
            "Each control point must contain 3 coordinates."
        )

    u_control = calculate_sqrt_chord_lengths(control_points)

    spline_tck, _ = splprep(
        control_points.T,
        u=u_control,
        s=smooth,
        k=2,
    )

    def evaluate(u_values):
        x_values, y_values, z_values = splev(
            u_values,
            spline_tck,
        )

        return np.column_stack(
            (x_values, y_values, z_values)
        )

    n_eval = max(int(n_eval), 2)

    u_dense = np.linspace(
        0.0,
        1.0,
        n_eval,
    )

    dense_points = evaluate(u_dense)

    dense_lengths = np.linalg.norm(
        dense_points[1:] - dense_points[:-1],
        axis=1,
    )

    cumulative_lengths = np.concatenate(
        ([0.0], np.cumsum(dense_lengths))
    )

    total_length = float(cumulative_lengths[-1])

    if verbose:
        print(
            f"Total length: {total_length:.6f}"
        )

    if total_length <= np.finfo(float).eps:
        return control_points[[0]], 0

    n_min = int(
        np.ceil(total_length / delta_max)
    )

    n_max = int(
        np.floor(total_length / delta_min)
    )

    if total_length <= delta_max:
        n_segments = 1

    elif n_min > n_max:
        n_segments = max(1, n_min)

    else:
        n_segments = max(
            1,
            (n_min + n_max) // 2,
        )

    if verbose:
        print(f"N_min = {n_min}")
        print(f"N_max = {n_max}")
        print(f"Initial N = {n_segments}")

    def sample(number_of_segments):
        target_lengths = np.linspace(
            0.0,
            total_length,
            int(number_of_segments) + 1,
        )

        u_samples = np.interp(
            target_lengths,
            cumulative_lengths,
            u_dense,
        )

        points = evaluate(u_samples)

        distances = np.linalg.norm(
            points[1:] - points[:-1],
            axis=1,
        )

        return points, distances

    visited = set()

    best_points = None
    best_n = n_segments
    best_J = float("inf")
    best_d_min = None
    best_d_max = None

    for iteration in range(1, max_iter + 1):

        if n_segments in visited:
            if verbose:
                print(
                    f"Cycle detected at N = {n_segments}."
                )
            break

        visited.add(n_segments)

        points, distances = sample(n_segments)

        d_min = float(distances.min())
        d_max = float(distances.max())

        if verbose:
            print(
                f"Iteration {iteration}: "
                f"N = {n_segments}, "
                f"d_min = {d_min:.6f}, "
                f"d_max = {d_max:.6f}"
            )

        # Bound-violation measure
        J = (
            max(0.0, delta_min - d_min)
            + max(0.0, d_max - delta_max)
        )

        if J < best_J:
            best_J = J
            best_points = points.copy()
            best_n = n_segments
            best_d_min = d_min
            best_d_max = d_max

        if (
            d_min >= delta_min
            and d_max <= delta_max
        ):
            break

        if d_max > delta_max:

            new_n = int(
                np.ceil(
                    n_segments
                    * d_max
                    / delta_max
                )
            )

            n_segments = max(
                n_segments + 1,
                new_n,
            )

        elif (
            d_min < delta_min
            and n_segments > 1
        ):

            new_n = int(
                np.floor(
                    n_segments
                    * d_min
                    / delta_min
                )
            )

            n_segments = max(
                1,
                new_n,
            )

        else:
            break

    if best_points is None:
        raise RuntimeError(
            "No discretized curve was generated."
        )

    if verbose and best_J > 0:
        print(
            "Warning: no integer N satisfies "
            "both bounds. "
            f"Closest result: N = {best_n}, "
            f"d_min = {best_d_min:.6f}, "
            f"d_max = {best_d_max:.6f}"
        )

    return best_points, best_n


def combine_sections(*sections):
    """Join path sections while removing repeated connection points."""

    arrays = []

    for index, section in enumerate(sections):

        section = np.asarray(
            section,
            dtype=float,
        )

        if (
            section.ndim != 2
            or section.shape[1] != 3
        ):
            raise ValueError(
                "Each section must have shape (N, 3)."
            )

        if index == 0:
            arrays.append(section)
        else:
            arrays.append(section[1:])

    return np.vstack(arrays)


def points_to_gcode(points):
    """Convert XYZ points to G1 G-code lines."""

    points = np.asarray(
        points,
        dtype=float,
    )

    return [
        f"G1 X{x:.12g} Y{y:.12g} "
        f"Z{z:.12g} E1"
        for x, y, z in points
    ]


def generate_pipe(
    theta,
    height1,
    height2,
    num_layers=20,
    segments1=3,
    segments2=3,
    delta_min=5.0,
    delta_max=7.5,
    output_dir="outputs",
):
    """Generate single-layer and multi-layer pipe G-code."""

    output_dir = Path(output_dir)
    output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    layer_dis = 5.0
    interval = layer_distance(
        layer_dis,
        theta,
    )

    nozzle_height = 0.0

    start_point = (
        63.0,
        450.505,
        nozzle_height,
    )

    point2 = (
        120.0,
        450.505,
        nozzle_height,
    )

    point3 = (
        120.0,
        450.505,
        nozzle_height + height1,
    )

    point4 = (
        0.0,
        450.505,
        nozzle_height + height1,
    )

    point5 = (
        0.0,
        450.505,
        nozzle_height,
    )

    point_c = (
        (point2[0] + point5[0]) / 2.0,
        450.505,
        nozzle_height + height2,
    )

    (
        point3_n,
        point4_n,
        end_point_n,
        point_c_n,
    ) = layer_project(
        theta,
        point2,
        point3,
        point4,
        point5,
        point_c,
        start_point,
        height1,
        height2,
    )

    section1 = divide_line(
        end_point_n,
        point5,
        segments1,
    )

    section2 = divide_line(
        point5,
        point4_n,
        segments2,
    )

    # The curve direction avoids an artificial
    # straight connector.
    section3, n_curve_segments = (
        interpolated_Curve_arclength(
            start_point=point4_n,
            middle_point=point_c_n,
            end_point=point3_n,
            delta_min=delta_min,
            delta_max=delta_max,
            n_eval=1000,
            max_iter=100,
            smooth=0.0,
            verbose=False,
        )
    )

    section4 = divide_line(
        point3_n,
        point2,
        segments2,
    )

    section5 = divide_line(
        point2,
        start_point,
        segments1,
    )

    single_layer_points = combine_sections(
        section1,
        section2,
        section3,
        section4,
        section5,
    )

    single_layer_lines = points_to_gcode(
        single_layer_points
    )

    all_layer_lines = []

    for layer_index in range(num_layers):

        layer_points = single_layer_points.copy()

        layer_points[:, 1] -= (
            interval * layer_index
        )

        if layer_points[0, 1] <= -400:
            continue

        all_layer_lines.extend(
            points_to_gcode(layer_points)
        )

    single_path = (
        output_dir
        / f"single_layer_{theta}.gcode"
    )

    final_path = (
        output_dir
        / f"final_{theta}.gcode"
    )

    single_path.write_text(
        "\n".join(single_layer_lines)
        + "\n",
        encoding="utf-8",
    )

    final_path.write_text(
        "\n".join(all_layer_lines)
        + "\n",
        encoding="utf-8",
    )

    print(
        f"Curve G1 segments: "
        f"{n_curve_segments}"
    )

    print(f"Saved: {single_path}")
    print(f"Saved: {final_path}")

    return single_layer_points, all_layer_lines