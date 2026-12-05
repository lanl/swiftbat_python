# Changes for swiftbat_python

## v 0.2.0 2026-12-04
- Swift has re-entered, so the clock-correction file, BAT catalog, and TLE archive are final.
  The last versions from HEASARC (clock v175, catalog `sw05001178001bcttb`, TLE archive epoch 26307.89)
  are shipped in `swiftbat/localdata/`.
- Removed the code that checked these files for staleness and downloaded replacements
  (`clockErrData.updateclockfiles`, `orbit.updateTLE`, the `~/.swift` and `/tmp` caches).
  The clock file is no longer searched for in `~/.swift/swiftclock` etc.
- Added `swiftbat.data`: trigger records from HEASARC's `swifttdrss` table (via TAP) and URLs of TDRSS
  time-tagged-event files (ported from the abandoned `getdata` branch).
- Swift TOO API pointing queries now give up after 30 s (`swinfo.TOO_TIMEOUT_S`, was swifttools' 120 s) and
  `PointingEntry.listfortimes` prints why the query failed and suggests `-a` instead of silently returning nothing.
- `swinfo`: removed the `-P/--ppst` option (it was parsed but never used); fixed `--attitude` (was only
  recognized as `-attitude`); `swinfo` with no time argument now says so and prints the usage instead of
  producing no output.
- Require `swifttools>=4` (otherwise some resolvers pick antique `boto3`/`six` versions that cannot be imported).
- `generaldir` classes renamed to PEP8 style (`HTTPDir`, `GeneralDir`, `FTPDir`, `LocalDir`);
  the old names remain as aliases. `matchPath` no longer fails when `matchdict` is omitted.

## v 0.1.7 2026-08-15
- Updated from old setup.py to pyproject.toml
- Fixed timezone aware vs naive comparison in clockfile freshness test.
- General version updating

## v 0.1.6 2025-12-17
- Update case and hours/degrees units for Simbad queries.

## v 0.1.5 2025-05-16

- Moved all conditions for the calculation of the exposure to be inside batExposure
- Made all returned values of batExposure be float values (both the area exposure and the cos(theta))
- Modified simbadlocation to be able to access table RA/Dec values based on lowercase or uppercase headers, which changes with different versions of astroquery
- Use `https` to access heasarc.
- Update TLEs less frequently (10 days is adequate for source visibility).

## v 0.1.4 2023-08-05

- Started CHANGES.md file
- Replace `pyephem` with `skyfield`
  - pyephem is no longer supported
- Pointing history replaced screen-scraping with `swifttool` database access
  - Appeared as DOS on the scraped website when I ran too often
- General decrufting
  - reformatted with black
  - Code still suffers from being the first Python I ever wrote, on python2.6
  - Some (but not much) type hinting)
- Requirements updated:
  - Python >= 3.9
  - astropy >= 5
  - skyfield >= 1.4
