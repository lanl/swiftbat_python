"""
Find and manage Swift data files from HEASARC

Trigger records come from the ``swifttdrss`` table at HEASARC
(https://heasarc.gsfc.nasa.gov/W3Browse/all/swifttdrss.html), queried through
astroquery's TAP interface.  Time-tagged-event (TTE) data for a trigger are found
by listing the HEASARC ``data/tdrss`` directory.

astroquery is imported only when a query is made, so importing this module is cheap.
"""

import datetime
import re
from functools import lru_cache

from .generaldir import HTTPDir
from .swutil import any2datetime, datetime2mjd

TDRSS_URL = "https://heasarc.gsfc.nasa.gov/FTP/swift/data/tdrss"
TDRSS_TABLE = "swifttdrss"


@lru_cache
def heasarc_tdrss_dir():
    return HTTPDir(TDRSS_URL)


def _naive_utc(t):
    """Convert a datetime, a string, or an MET to a naive UTC datetime
    (the convention used in swutil)"""
    if isinstance(t, datetime.datetime):
        if t.tzinfo is not None:
            t = t.astimezone(datetime.UTC).replace(tzinfo=None)
        return t
    return any2datetime(t)


def tte_urls(trignum, time, matchstring="bevshsp_uf.evt"):
    """The URLs of time-tagged-event data for a specific trigger

    trignum: Trigger number (or TARGET_ID)
    time: datetime of trigger (naive times are taken to be UTC)
    matchstring: must be a straight string or a python regex (i.e. not a shell
        wildcard string) found in the filename
    Returns a list of URLs, empty if there is no match, e.g. if the data are not yet
    (or no longer) in the HEASARC tdrss directory.
    """
    time = _naive_utc(time)
    tdrssdir = heasarc_tdrss_dir()
    subdir = f"{time:%Y_%m}/{int(trignum):08d}000"
    try:
        files = tdrssdir.files(subdir)
    except Exception:  # directory doesn't exist
        return []
    return [f"{tdrssdir.url}/{subdir}/{f}" for f in files if re.search(matchstring, f)]


def _range_clause(column, values):
    """ADQL for column == value, or a range from the extremes of a list of values"""
    values = list(values)
    if len(values) == 1:
        return f"{column} = {values[0]}"
    return f"{column} BETWEEN {min(values)} AND {max(values)}"


def _triggerquery(time=None, timewindow_d=1 / 24, trignum=None, where=None):
    """Build the ADQL query used by triggerrecords"""
    clauses = []
    if time is not None:
        if isinstance(time, (list, tuple)) and not isinstance(time, str):
            times = [_naive_utc(t_) for t_ in time]
        else:
            times = [_naive_utc(time)]
        mjds = [datetime2mjd(t_) for t_ in times]
        if len(mjds) == 1:
            mjds = [mjds[0] - timewindow_d, mjds[0] + timewindow_d]
        clauses.append(_range_clause("time", mjds))
    if trignum is not None:
        try:
            trignum = [int(tr_) for tr_ in trignum]
        except TypeError:
            trignum = [int(trignum)]
        clauses.append(_range_clause("target_id", trignum))
    if where:
        clauses.append(f"({where})")
    query = f"SELECT * FROM {TDRSS_TABLE}"
    if clauses:
        query += " WHERE " + " AND ".join(clauses)
    return query + " ORDER BY time"


def triggerrecords(
    time=None, timewindow_d=1 / 24, trignum=None, where=None, force=False
):
    """Get trigger records from the 'swifttdrss' table of HEASARC

    Table definition:
    https://heasarc.gsfc.nasa.gov/W3Browse/all/swifttdrss.html
    Do your own Quality Control on the results

    time can be a single value (which will be extended by timewindow_d days
        on each side) or a list, where the extreme values will be used as a range.
        Anything understood by swutil.any2datetime, or a datetime.
    trignum can be a single value, or a list where the extreme values
        will be used as an inclusive range
    where: an additional ADQL condition on the table's (lower case) columns,
        e.g. "bat_peak_rate > 1000"
    force: required to retrieve the whole table (no time, trignum, or where)

    time gets converted to an MJD to match the 'time' column of the result
    trignum goes to the 'target_id' column.

    Returns an astropy Table.
    """
    if time is None and trignum is None and not where and not force:
        raise RuntimeError("If you want the full table, set force=True")
    from astroquery.heasarc import Heasarc

    query = _triggerquery(
        time=time, timewindow_d=timewindow_d, trignum=trignum, where=where
    )
    return Heasarc.query_tap(query).to_table()
