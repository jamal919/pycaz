# -*- coding: utf-8 -*-
import pandas as pd
from pathlib import Path
import logging

from pycaz.typing import PathLike

def read_txt_archive(fdir:PathLike, reindex_freq="1h") -> pd.DataFrame:
    """Read data from the txt archive of REFMAR data obtained from data.shom.fr

    Args:
        fdir (PathLike): path containing the shom dataset in .txt format
        reindex_freq (str, optional): frequency for reindexing the combined data. Defaults to "1h". None for no raw data.

    Returns:
        pd.DataFrame: Timeseries with "Datetime", "Value", "Flag"
    """
    tempdata = pd.DataFrame()
    fnames = list(Path(fdir).glob("*.txt"))
    fnames.sort()
    logging.info(f"Found {len(fnames)} files in {fdir}")
    for fname in fnames:
        logging.debug(f"Processing {fname}")
        df = pd.read_csv(
            fname, 
            comment="#", 
            sep=";", 
            header=None, 
            names=["Datetime", "Value", "Flag"], 
            parse_dates=["Datetime"], dayfirst=True
        ).set_index("Datetime")

        tempdata = pd.concat([tempdata, df])

    if reindex_freq is None:
        logging.info("Returning merged dataset without reindexing time")
        data = tempdata
    else:
        logging.info(f"Returning dataset aligned to a regular {reindex_freq} index, introducing missing values if needed")
        data = pd.DataFrame(index=pd.date_range(start=tempdata.index[0], end=tempdata.index[-1], freq=reindex_freq))
        data = data.join(tempdata, how="left")
    
    return(data)