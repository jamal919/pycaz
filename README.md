# pycaz - a package for doing work!

`pycaz`, a play on sounds on package, is a python package gathering the analysis tools developed during modelling with
SCHISM, but now expanded to contains all sorts of analysis and modelling functionalities. The original package was
called (vary unoriginally) pyschism. However, following the development of the toolbox by the SCHISM/NOAA
called [pyschism](https://github.com/schism-dev/pyschism), the name is released for their use and `pycaz` was born.

The name `pycaz` comes from combination of `py` (obviously short form of python) and `caz` (from Bengali word "কাজ",
which means work). It is also intended as a pun since `pycaz` can also be read like 'package' (an proudly bloated package to
collect together processing, analysis, tools, workflows etc).

Being a collection of different types of analysis, pre- and post-processing methods, some modules follows a more
object-oriented pattern, and some follows a more functional/procedural pattern. The documentation of the modules are not
yet well-developed, and will be incorporated in a best-effort basis. Please consult the function docstring more details.

# Installation

For best experience, the package should be installed in a conda environment, which can be obtained through any conda
distribution such as [anaconda](https://www.anaconda.com/download), [miniconda](https://docs.anaconda.com/free/miniconda/),
or [miniforge](https://conda-forge.org/download/).

[!NOTE]
Due to licensing issues with anaconda and miniconda, miniforge is now the preferred method to install conda. It has some
benefits over miniconda, perticularly having `conda-forge` as the default repository.


```shell
conda create -n pycaz \
            -c conda-forge \
            python \  #python=3.13 for fixing to last known working version
            numpy scipy matplotlib \
            pandas openpyxl xlrd \
            xarray[complete] netcdf4 rioxarray \
            cmocean cmcrameri \
            utide \
            tqdm \
            pyproj cartopy geopandas shapely \
            beautifulsoup4 lxml fastkml f90nml \
            ipykernel jupyterlab jupyter notebook ipywidgets jupyter_contrib_nbextensions \
            hydromt hydromt_sfincs \
            wavespectra \
            cdsapi herbie-data earthaccess
```

[!TIP]
Set python=3.13 if you have problem while using the latest python version. You can remove the existing conda environment with
`conda env remove -n pycaz`. Remember to run `conda deactivate` if the `pycaz` is activated.

Then the toolbox can be installed using -

```shell
git clone https://github.com/jamal919/pycaz
cd pycaz
conda activate pycaz
pip install -e . # soft install allows for development too
```

If you do not want to install the toolbox, or want to use it in a development mode then do the following the in the
beginning of your python script/notebook -

```python
import sys

sys.path.append('/path/to/pycaz')  # the outer directory downloaded from git

# now the modules/functions can be loaded as necessary
from pycaz.cyclone.jtwc import read_jtwc
```

# Variable naming and typing

This section is intended for documenting some variable naming convention. It will evolve over time based on refactoring.
The variables are generally snake_case, classes are CamelCase.

- `fn`: file
- `fdir`: directory

Typing should be used as much as possible. Typing types are organized into `typing.py`, which should be imported instead
of the typing module for consistency. This allows also making selective loading when needed.

# Contact

If you find any bug, please report in the [repo issues](https://github.com/jamal919/pycaz/issues).
