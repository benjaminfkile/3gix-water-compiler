"""Reduce sampled hourly ERA5 wave fields to twelve mean months.

usage: waves_reduce.py RAW_DIR OUT_FILE
RAW_DIR holds <variable>.<YYYYMMDD>.nc files of the three wave variables
(one day of 24 hours each, 721 x 1440, packed int16).
Writes OUT_FILE (NetCDF4): month (12), latitude (721, north first),
longitude (1440, from 0 east): swh (mean significant height, m), mwp (mean
period, s), east and north (the mean, weighted by height squared, of the unit
vector of the direction the waves travel toward), count (hours averaged).
Cells with fewer than 72 hours in a month (a tenth of those sampled) are NaN
with count 0.
"""
import glob, os, sys
import numpy as np
import netCDF4

raw, out = sys.argv[1], sys.argv[2]
H = "significant_height_of_combined_wind_waves_and_swell"
P = "mean_wave_period"
D = "mean_wave_direction"


def read(path, name):
    d = netCDF4.Dataset(path)
    d.set_auto_maskandscale(False)
    v = d[name]
    x = v[:]
    ok = x != v._FillValue
    val = x.astype(np.float64) * v.scale_factor + v.add_offset
    lat, lon = d["latitude"][:], d["longitude"][:]
    d.close()
    return val, ok, lat, lon


shape = (12, 721, 1440)
sh, sp, se, sn, sw = (np.zeros(shape) for _ in range(5))
n = np.zeros(shape, np.int64)
lat = lon = None
for f in sorted(glob.glob(os.path.join(raw, H + ".*.nc"))):
    day = f.rsplit(".", 2)[1]
    m = int(day[4:6]) - 1
    h, okh, lat, lon = read(f, "swh")
    p, okp, _, _ = read(os.path.join(raw, f"{P}.{day}.nc"), "mwp")
    d, okd, _, _ = read(os.path.join(raw, f"{D}.{day}.nc"), "mwd")
    ok = okh & okp & okd
    w = np.where(ok, h * h, 0.0)
    r = np.radians(d)
    sh[m] += np.where(ok, h, 0.0).sum(0)
    sp[m] += np.where(ok, p, 0.0).sum(0)
    se[m] += (w * -np.sin(r)).sum(0)
    sn[m] += (w * -np.cos(r)).sum(0)
    sw[m] += w.sum(0)
    n[m] += ok.sum(0)
    print(day, flush=True)

with np.errstate(invalid="ignore", divide="ignore"):
    swh, mwp = sh / n, sp / n
    east, north = se / sw, sn / sw
# A month with under a tenth of its hours (sea mostly under ice) says too
# little: no value there.
few = n < 72
for a_ in (swh, mwp, east, north):
    a_[few] = np.nan
n[few] = 0
o = netCDF4.Dataset(out, "w")
o.createDimension("month", 12)
o.createDimension("latitude", 721)
o.createDimension("longitude", 1440)
o.createVariable("latitude", "f8", ("latitude",))[:] = lat
o.createVariable("longitude", "f8", ("longitude",))[:] = lon
for name, a in (("swh", swh), ("mwp", mwp), ("east", east), ("north", north)):
    o.createVariable(name, "f4", ("month", "latitude", "longitude"), zlib=True)[:] = a.astype(np.float32)
o.createVariable("count", "i4", ("month", "latitude", "longitude"), zlib=True)[:] = n
o.source = "ERA5 hourly data on single levels, days 1, 6, 11, 16, 21, 26 of every month of 2016 to 2020"
o.close()
