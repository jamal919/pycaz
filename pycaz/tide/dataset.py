# -*- coding: utf-8 -*-

from __future__ import annotations

from abc import ABC, abstractmethod

import numpy as np
import pandas as pd
import xarray as xr
from scipy.interpolate import RegularGridInterpolator

from pycaz.typing import ArrayLike, PathLike, Literal
from .interpolate import interp_complex_2D
from .utilities import grid_around, to_cartesian, to_polar


# Abstract Dataset Class
# Each dataset derived from this class must contain the defined properties and methods at minimum
class Dataset(ABC):
    @property
    @abstractmethod
    def grid_type(self):
        pass

    @property
    @abstractmethod
    def lon(self):
        pass

    @property
    @abstractmethod
    def lat(self):
        pass

    @property
    @abstractmethod
    def amp(self):
        pass

    @property
    @abstractmethod
    def pha(self):
        pass

    @property
    @abstractmethod
    def values(self):
        pass

    @abstractmethod
    def interp(self):
        pass

    @abstractmethod
    def __repr__(self):
        pass

    @abstractmethod
    def _repr_html_(self):
        pass

    @abstractmethod
    def to_netcdf(self, fn):
        pass


# Class definitions
class PointsDataset(Dataset):
    def __init__(self, dataset: xr.Dataset, units: dict):
        """
        A class to contain the `amp` and `pha` on a list of `points`

        :param dataset: xarray dataset containing the `amp` and `pha`
        :param units: units dictionary, e.g., {"amp":"m", "pha":"degrees"}
        """
        self.ds = dataset
        self.units = units

    @property
    def grid_type(self):
        return "points"

    @property
    def lat(self):
        return self.ds["lat"]

    @property
    def lon(self):
        return self.ds["lon"]

    @property
    def amp(self):
        return self.ds["amp"]

    @property
    def pha(self):
        return self.ds["pha"]

    @property
    def values(self):
        return np.vstack([self.amp, self.pha]).T

    def interp(self):
        raise Exception("Interpolation is not yet implemented for PointsDataset")

    def to_netcdf(self, fn: PathLike, **kwargs):
        self.ds.to_netcdf(fn, **kwargs)

    def __repr__(self):
        return self.ds.__repr__()

    def _repr_html_(self):
        return self.ds._repr_html_()


class GriddedDataset(Dataset):
    def __init__(self, dataset: xr.Dataset, units: dict):
        """
        A class to contain the `amp` and `pha` on a regular `lat-lon` grid

        :param dataset: xarray dataset containing the `amp` and `pha`
        :param units: units dictionary, e.g., {"amp":"m", "pha":"degrees"}
        """

        self.ds = dataset
        self.units = units

    @property
    def grid_type(self):
        return "structured"

    @property
    def lon(self):
        return self.ds["lon"]

    @property
    def lat(self):
        return self.ds["lat"]

    @property
    def amp(self):
        return self.ds["amp"]

    @property
    def pha(self):
        return self.ds["pha"]

    @property
    def values(self):
        return np.stack([self.amp, self.pha]).T  # ()

    def _interp_complex(self, **kwargs):
        """Interpolate amp,pha pair in complex cartesian coords

        Args:
            **kwargs: interpolation keywords passed to xarray.Dataset.interp command, e.g., lon, lat, method

        Returns:
            xr.Dataset: interpolated amp,pha dataset with variable attributes from the input
        """
        ds_uv = to_cartesian(self)
        ds_uv_interp = ds_uv.interp(**kwargs)
        ds_amp_pha = to_polar(ds_uv_interp)

        ds_amp_pha.amp.attrs = self.amp.attrs
        ds_amp_pha.pha.attrs = self.pha.attrs
        return ds_amp_pha

    def _interp_xy(
            self,
            xy: ArrayLike,
            method: Literal["complex", "linear", "nearest"] = "complex") -> PointsDataset:
        """
        Internal method to interpolate xy points. This method is not intended for consumption.

        :param xy: Array of xy points
        :param method: Methods to use between complex, linear, nearest
        :return: PointsDataset
        """
        ds_points = create_points_dataset(xy)

        if method == "complex":
            ds_interp = self._interp_complex(lon=ds_points.lon, lat=ds_points.lat)
        else:
            ds_interp = self.interp(lon=ds_points.lon, lat=ds_point.lat, method=method)

        # Add the amp/pha to ds_points
        ds_points = ds_points.assign(amp=ds_interp.amp, pha=ds_interp.pha)

        # Adding attributes
        ds_points.lon.attrs = self.lon.attrs
        ds_points.lat.attrs = self.lat.attrs
        ds_points.attrs = self.ds.attrs

        return PointsDataset(dataset=ds_points, units=self.units)

    def _interp_ds(
            self,
            method: Literal["complex", "linear", "nearest"] = "linear",
            **kwargs) -> GriddedDataset:
        """
        Internal method for interpolate dataset

        :param method: Method to use for interpolation
        :param kwargs: Keywords to be userd for interpolation
        :return: GriddedDataset
        """
        if method == "complex":
            ds_interp = self._interp_complex(**kwargs)
            ds_interp.attrs = self.ds.attrs
        else:
            ds_interp = self.ds.interp(method=method, **kwargs)

        return GriddedDataset(dataset=ds_interp, units=self.units)

    def interp(
            self,
            xy: ArrayLike = None,
            method: Literal["complex", "linear", "nearest"] = "linear",
            **kwargs) -> Dataset:
        """
        Interpolate to a grid or a list of points

        :param xy: List of points. Defaults to None (all points in the Atlas)
        :param method: Method to use for interpolation from "complex", "linear", "nearest"
                Use "complex" for interpolation using coupled interpolation method of Xu et al.
                Defaults to "linear".
        :param extrapolate: Controls how out of the bound interpolation is done.
                "spherical" extrapolation goes around the grid for interpolation. Correct choice for global grid.
                "nearest" extrapolation takes the nearest value for extrapolation.
                Defaults to "spherical".
        :param kwargs: "lon", "lat" values for interpolate in a grid defined by provided values. xy must be None in this case.
        :return: Interpolated Atlas
        """
        if xy is not None:
            # we are doing an xy interpolate
            ds_interp = self._interp_xy(xy=xy, method=method)
        else:
            if len(kwargs) == 0:
                raise Exception("Dataset interpolation requires keyworded lon and/or lat values")
            else:
                ds_interp = self._interp_ds(method=method, **kwargs)

        return ds_interp

    # routing xarray sel function
    def _sel_ds(self, **kwargs) -> GriddedDataset:
        dataset = self.ds.sel(**kwargs)
        return GriddedDataset(dataset=dataset, units=self.units)

    # returning a list of values
    def _sel_xy(self, xy: np.ndarray) -> PointsDataset:
        """
        Return a list of values a given xy points.

        :param xy: xy needs to be a [2, n], or [n, 2] (preferred) [lon, lat] pairs, otherwise exception is raised.
        :return: PointsDataset
        """
        xy = np.atleast_2d(xy)

        points = xr.DataArray(data=np.arange(len(xy)), dims="points")
        lon = xr.DataArray(data=xy[:, 0], dims=("points"), coords={"points": points})
        lat = xr.DataArray(data=xy[:, 1], dims=("points"), coords={"points": points})

        amp = xr.DataArray(
            data=[self.amp.sel(lon=x[0], lat=x[1]).values for x in xy],
            dims="points",
            coords={"points": points})
        pha = xr.DataArray(
            data=[self.pha.sel(lon=x[0], lat=x[1]).values for x in xy],
            dims="points",
            coords={"points": points})

        ds = xr.Dataset({"lon": lon, "lat": lat, "amp": amp, "pha": pha})

        return PointsDataset(dataset=ds, units=self.units)

    def sel(self, xy: ArrayLike = None, **kwargs):
        """
        Select part of the atlas either based on xy points, or lon, lat lists provided using lon, lat keywords.
        :param xy: xy needs to be a [2, n], or [n, 2] (preferred) [lon, lat] pairs, otherwise exception is raised
        :param kwargs: lon, lat keyworded list of points
        :return: PointDataset or GriddedDataset
        """
        if xy is not None:
            ds_sel = self._sel_xy(xy=xy)
        else:
            if len(kwargs) == 0:
                raise Exception("Dataset selection requires keyworded lon and/or lat values")
            else:
                ds_sel = self._sel_ds(**kwargs)

        return ds_sel

    # routing xarray isel function
    def _isel_ds(self, **kwargs):
        dataset = self.ds.isel(**kwargs)
        return GriddedDataset(dataset=dataset, units=self.units)

    # returning a list of values
    def _isel_ij(self, ij: np.ndarray):
        """
        Return a list of values a given ij points.

        :param ij: ij needs to be a [2, n], or [n, 2] (preferred) [lon, lat] pairs, otherwise exception is raised.
        :return: PointsDataset
        """
        ij = np.atleast_2d(ij)

        points = xr.DataArray(data=np.arange(len(ij)), dims="points")
        lon = xr.DataArray(data=self.lon[ij[:, 0]], dims=("points"), coords={"points": points})
        lat = xr.DataArray(data=self.lat[ij[:, 1]], dims=("points"), coords={"points": points})

        amp = xr.DataArray(
            data=[self.amp.isel(lon=x[0], lat=x[1]).values for x in ij],
            dims="points",
            coords={"points": points})
        pha = xr.DataArray(
            data=[self.pha.isel(lon=x[0], lat=x[1]).values for x in ij],
            dims="points",
            coords={"points": points})

        ds = xr.Dataset({"lon": lon, "lat": lat, "amp": amp, "pha": pha})

        return PointsDataset(dataset=ds, units=self.units)

    def isel(self, ij=None, **kwargs):
        if ij is not None:
            sel = self._isel_ij(ij=ij)
        else:
            if len(kwargs) == 0:
                raise Exception("Dataset isel requires keyworded lon and/or lat indices")
            else:
                sel = self._isel_ds(**kwargs)

        return sel

    def __repr__(self):
        return self.ds.__repr__()

    def _repr_html_(self):
        return self.ds._repr_html_()

    # save to a file
    def to_netcdf(self, fn: PathLike, **kwargs):
        """
        Save the Dataset to netcdf file

        :param fn: Filename where to be saved
        :param kwargs: kwargs to be passed to xr.Dataset.to_netcdf()
        :return:
        """
        self.ds.to_netcdf(fn, **kwargs)


# load a netcdf dataset and set the longitude convention to [-180, 180] if lon180 is true
def read_gridded_dataset(
        fn: PathLike,
        lon180: bool = False,
        units: str | dict = "auto",
        variables: str | dict = "auto"):
    """
    Read a gridded netcdf tidal dataset

    :param fn: File path.
    :param lon180: Convert to longitude convention -180/180 if True. Defaults to False.
    :param units: Dict with units. e.g., `{"amp":"m", "pha":"degrees"}`.
        Allowed pha units are - "degrees", "radians"
        Defaults to "auto".
    :param variables: Dict with variable mapping, e.g., `{"amp":"amplitude", "pha":"phase", "lon":"lon", "lat":"lat"}`
        Defaults to "auto".
    :return:
    """
    ds = xr.open_dataset(fn)

    # mapping lon, lat, amp, pha
    lon_varients = ["lon", "longitude"]
    lat_varients = ["lat", "latitude"]
    amp_varients = ["amp", "amplitude", "A"]
    pha_varients = ["pha", "phase", "g"]
    var_fields = ["lon", "lat", "amp", "pha"]
    unit_fields = ["amp", "pha"]
    pha_units = ["degrees", "radians"]

    # Variable mapping
    if isinstance(variables, str):
        ds_kw = {}

        # find lon name, can be in both coords and data_vars
        for lon in lon_varients:
            if lon in ds.coords.keys():
                ds_kw["lon"] = lon

        # find lat name, can be in both coords, and data_vars
        for lat in lat_varients:
            if lat in ds.coords.keys():
                ds_kw["lat"] = lat

        # find amp name, should be in data_vars
        for amp in amp_varients:
            if amp in ds.data_vars.keys():
                ds_kw["amp"] = amp

        # find pha name, should be in data_vars
        for pha in pha_varients:
            if pha in ds.data_vars.keys():
                ds_kw["pha"] = pha
    elif isinstance(variables, dict):
        for field in var_fields:
            if field not in variables:
                raise Exception(f"Variable mapping should contain variable name for {field}")

        ds_kw = variables
    else:
        raise Exception(f"Variable mapping can either be auto, or a dictionary.")

    # Rename variables to lon, lat, amp, pha
    ds = ds.rename_vars({
        ds_kw["lon"]: "lon",
        ds_kw["lat"]: "lat",
        ds_kw["amp"]: "amp",
        ds_kw["pha"]: "pha"
    })

    # Convertion to lon180
    if lon180:
        ds.coords["lon"] = (ds.coords["lon"] + 180) % 360 - 180
        ds = ds.sortby(ds.lon)

    # Find units
    if isinstance(units, str):
        units = {
            "amp":ds.amp.units,
            "pha":ds.pha.units
        }
    elif isinstance(units, dict):
        for unit in unit_fields:
            if unit not in units:
                raise Exception(f"Unit mapping should contain variable name for {unit}")

        units = dict(units)
    else:
        raise Exception(f"Unit mapping can either be auto, or a dictionary.")

    if units["pha"] not in pha_units:
        raise Exception(f"{units['pha']} not in allowed pha units - {pha_units}")

    return GriddedDataset(dataset=ds, units=units)


def read_points_dataset():
    raise NotImplementedError()


def create_points_dataset(xy:ArrayLike) -> xr.Dataset:
    """Create a point xarray dataset from a set of xy points

    Args:
        xy (ArrayLike): An (N, 2) set of points

    Raises:
        Exception: If the xy is not the correct size

    Returns:
        xr.Dataset: A point dataset with `lon` and `lat` variables along points coords
    """
    xy = np.array(xy)
    nrows, ncols = xy.shape
    if ncols != 2:
        raise Exception(f"An array of lon, lat is expected with size (N, 2), found ({nrows}, {ncols})")
    
    points = xr.DataArray(data=np.arange(len(xy)), dims="points")
    lon = xr.DataArray(data=xy[:, 0], dims=("points"), coords={"points": points})
    lat = xr.DataArray(data=xy[:, 1], dims=("points"), coords={"points": points})
    ds = xr.Dataset({
        "lon":lon,
        "lat":lat
    })
    return ds
