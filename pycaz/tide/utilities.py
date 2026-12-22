# -*- coding: utf-8 -*-

import numpy as np
import matplotlib.tri as mtri
import xarray as xr

from pycaz.typing import Literal, ArrayLike

def to_cartesian(ds:xr.Dataset) -> xr.Dataset:
    """Convert amp,pha to cartesian coords u,v

    u = amp * cos(pha)
    v = amp * sin(pha)

    Args:
        ds (xr.Dataset): dataset containing amp, pha variables. pha is expected in degrees phase-lag.

    Returns:
        xr.Dataset: converted dataset of u and v
    """
    pha = np.radians(ds.pha)
    u = ds.amp * np.cos(pha)
    v = ds.amp * np.sin(pha)

    ds_out = xr.Dataset({
        "u":u,
        "v":v
    })
    return ds_out

def to_polar(ds:xr.Dataset) -> xr.Dataset:
    """Convert u,v to amp,pha coordinates

    Args:
        ds (xr.Dataset): dataset containing u and v variables, e.g., generated with to_cartesian

    Returns:
        xr.Dataset: converted dataset of amp and pha
    """
    amp = np.hypot(ds.u, ds.v)
    pha = np.degrees(np.atan2(ds.v, ds.u))

    ds_out = xr.Dataset({
        "amp":amp,
        "pha":pha
    })

    return ds_out


def coutier_classification(
        m2_a: ArrayLike,
        s2_a: ArrayLike,
        o1_a: ArrayLike,
        k1_a: ArrayLike) -> ArrayLike:
    """
    Compute the tidal classification, Courtier criterion, “C”, based on Pugh and Woodworth, 2014.

    :param m2_a: Amplitude of m2.
    :param s2_a: Amplitude of s2.
    :param o1_a: Amplitude of o1.
    :param k1_a: Amplitude of k1.
    :return: Coutier criterion
    """
    c = (o1_a + k1_a) / (m2_a + s2_a)
    return c


def dirunal_inequality(
        m2_g: ArrayLike,
        o1_g: ArrayLike,
        k1_g: ArrayLike) -> ArrayLike:
    """
    Compute diurnal inequality based on Balay, 1952.

    Ref: Balay, M. A. (1952). Determination of Plane of Reduction of Soundings in any Place. The International Hydrographic Review.

    :param m2_g: Phase of m2, degrees.
    :param o1_g: Phase of o1, degrees.
    :param k1_g: Pase of k1, degrees.
    :return: Diurnal inequality defined by Balay, 1952.
    """
    two_k = m2_g - (o1_g + k1_g)
    return two_k


def grid_around(
        xy: ArrayLike,
        grid_x: ArrayLike,
        grid_y: ArrayLike,
        extrapolate: Literal["spherical", "nearest"] = "spherical") -> np.ndarray:
    """
    Returns the surrounding grid nodes.

    Finds the surrounding nodes from the structured grid defined by `grid_lon` and `grid_lat` at the location defined
    by `point_lon`, `point_lat`. The returning results are a tuple [[lon_west, lon_east], [lat_south, lat_north]]

    If `extrapolate` is `spherical`, then the west and south rounds the world. For example, if a point (lon=0.01) is
    chosen in a lon grid [0.025, 360], then the right side of the grid pixel will be 0.025, and the left pixel will be 360.

    If `extrapolate` is `nearest`, it will just select the nearest neighbour.

    :param xy: Point location [x, y]
    :param grid_x: Grid x points list
    :param grid_y: Grid y points list
    :param extrapolate: Extrapolate method. Defaults to "spherical".
    :return: [[lon_west, lon_east], [lat_south, lat_north]]
    """
    grid_x = np.atleast_1d(grid_x)
    grid_y = np.atleast_1d(grid_y)
    xy = np.atleast_1d(xy)

    ieast = np.argmax(xy[0] <= grid_x)
    if ieast == 0:
        iwest = (ieast - 1) * (extrapolate == "spherical") + ieast * (extrapolate == "nearest")
    else:
        iwest = ieast - 1
    surrounding_lon = grid_x[[iwest, ieast]]

    inorth = np.argmax(xy[1] <= grid_y)
    if inorth == 0:
        isouth = (inorth - 1) * (extrapolate == "spherical") + inorth * (extrapolate == "nearest")
    else:
        isouth = inorth - 1

    surrounding_lat = grid_y[[isouth, inorth]]

    # returning surrounding nodes in counter-clockwise order
    surrounding_nodes = np.array([
        [surrounding_lon[0], surrounding_lat[0]],  # [west, south]
        [surrounding_lon[1], surrounding_lat[0]],  # [east, south]
        [surrounding_lon[1], surrounding_lat[1]],  # [east, north]
        [surrounding_lon[0], surrounding_lat[1]]  # [west, north]
    ])

    return surrounding_nodes


def tri_around(
        xy: np.ndarray,
        triang: mtri.Triangulation) -> np.ndarray:
    """
    Finds the surrounding nodes in a triangular mesh.

    :param xy: Node coordinates list [[x, y], [x, y]...]
    :param triang: Triangulation of the mesh
    :return: Triangle coordinates for each xy points
    """
    raise NotImplementedError



