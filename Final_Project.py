# all imports
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.image as mpimg

import astropy
from astropy.io import fits
from astropy.io import ascii
from astropy.table import Table, join
from astropy.coordinates import SkyCoord
import astropy.units as u

import gala
from gala.coordinates import GD1Koposov10

# adding in Milky Way Mapper data
MWM_data = fits.open('mwmAllStar-0.8.fits')
data = MWM_data[2].data
hdr = MWM_data[0].header
col = MWM_data[1].columns

Data_Table = Table(MWM_data[2].data)

# col

rng = np.random.default_rng(42)

# grabbing essential data tables
ra = np.asarray(Data_Table["ra"], dtype = float)
dec = np.asarray(Data_Table["dec"], dtype = float)
pmra = np.asarray(Data_Table["pmra"], dtype = float)
pmde = np.asarray(Data_Table["pmde"], dtype = float)
e_pmra = np.asarray(Data_Table["e_pmra"], dtype = float)
e_pmde = np.asarray(Data_Table["e_pmde"], dtype = float)

# want data that actually have values
valid = (np.isfinite(ra) &
    np.isfinite(dec) &
    np.isfinite(pmra) &
    np.isfinite(pmde) &
    np.isfinite(e_pmra) &
    np.isfinite(e_pmde) &
    (e_pmra > 0) &
    (e_pmde > 0))

# still want to keep indices in their order
original_indices = np.where(valid)[0]

# transforming our ra, dec, etc to GD-1 stream coordinates
def to_gd1(pmra_values, pmde_values, ra_values = None, dec_values = None):
    if ra_values is None:
        ra_values = ra[valid]
    if dec_values is None:
        dec_values = dec[valid]

    coords = SkyCoord(ra=ra_values * u.deg,
        dec=dec_values * u.deg,
        pm_ra_cosdec=pmra_values * u.mas/u.yr,
        pm_dec=pmde_values * u.mas/u.yr,
        frame="icrs")

    gd1 = coords.transform_to(GD1Koposov10())

    return (gd1.phi1.wrap_at(180*u.deg).deg,
        gd1.phi2.deg,
        gd1.pm_phi1_cosphi2.to_value(u.mas/u.yr),
        gd1.pm_phi2.to_value(u.mas/u.yr))

# now we have phi and proper motion in the GD-1 coordinate system
phi1, phi2, pm_phi1, pm_phi2 = to_gd1(pmra[valid], pmde[valid])

print("Stars with valid data:", len(phi1))


# # want to set up some kind of parameters with wiggle room, based on previous literature
pm1_center = -6.75       # mas/yr^-1
pm2_center = -0.35       # mas/yr^-1

pm1_width = 2.25         # mas/yr^-1
pm2_width = 1.35         # mas/yr^-1

# based on literature where we select stars that have phi2 < 1 degree
phi2_width = 1.0         # degrees


def passes_gd1(phi2, pm1, pm2):
    return ((np.abs(phi2) < phi2_width) &
        (np.abs(pm1 - pm1_center) < pm1_width) &
        (np.abs(pm2 - pm2_center) < pm2_width))


# creating a spatial mask, also based on previous literature, we aren't looking at the entire sky but rather where we know that the gd-1 stellar stream is roughly
spatial_mask = ((phi1 > -100) &
    (phi1 < 30) &
    (np.abs(phi2) < 5))

candidate_indices = np.where(spatial_mask)[0]

candidate_pmra = pmra[valid][candidate_indices]
candidate_pmde = pmde[valid][candidate_indices]

candidate_e_pmra = e_pmra[valid][candidate_indices]
candidate_e_pmde = e_pmde[valid][candidate_indices]

candidate_ra = ra[valid][candidate_indices]
candidate_dec = dec[valid][candidate_indices]

# now we do the monte carlo method, where we sample each star 200 times
N_MC = 200

membership_count = np.zeros(len(candidate_indices), dtype=int)

# it adds the errors and checks to see if the star still fits within our parameters
for k in range(N_MC):
    # adds in measurement error
    pmra_mc = candidate_pmra + rng.normal(0, candidate_e_pmra)
    pmde_mc = candidate_pmde + rng.normal(0, candidate_e_pmde)

    # converts it into gd-1 coordinates
    _, phi2_mc, pm1_mc, pm2_mc = to_gd1(pmra_mc,
        pmde_mc,
        candidate_ra,
        candidate_dec)

# adds the star to the membership_count if it passes the check
    membership_count += passes_gd1(phi2_mc, pm1_mc, pm2_mc)

# just a visualizer for the process
    if (k + 1) % 25 == 0:
        print(f"Completed {k + 1}/{N_MC}")

# membership probability
p_mem = membership_count / N_MC

print("\nMonte Carlo complete!")
print("Median selection fraction:", np.median(p_mem))
print("Stars with p >= 0.5:", np.sum(p_mem >= 0.5))
print("Stars with p >= 0.8:", np.sum(p_mem >= 0.8))


# now we want the ids for the stars we grabbed that have high confidence of being a member star
high_confidence = p_mem >= 0.8
gd1_candidates = Table()
gd1_candidates["catalogue_index"] = original_indices[candidate_indices][high_confidence]
gd1_candidates["gaia_dr3_source_id"] = (Data_Table["gaia_dr3_source_id"][gd1_candidates["catalogue_index"]])

# let's also create a table for all the relevant data
mwm = Table()

mwm["gaia_dr3_source_id"] = Data_Table["gaia_dr3_source_id"]
mwm["v_rad"] = Data_Table["v_rad"]
mwm["zgr_fe_h"] = Data_Table["zgr_fe_h"]
mwm["zgr_e_fe_h"] = Data_Table["zgr_e_fe_h"]

# based on the last time i did something like this, without monte carlo, we also want to make sure our table has all unique ids
mwm.sort("gaia_dr3_source_id")
_, unique_idx = np.unique(mwm["gaia_dr3_source_id"], return_index=True)
mwm = mwm[np.sort(unique_idx)]

# now we cross-match the stars we got from this process, from the stars in our data
matched = join(gd1_candidates, mwm, keys = "gaia_dr3_source_id", join_type = "inner")

print("Matched stars:", len(matched))
matched


plt.figure(figsize=(12, 7))

# plotting all stars
plt.scatter(
    phi1[candidate_indices],
    phi2[candidate_indices],
    s = 3,
    alpha = 0.2,
    color = "gray",
    label = "All spatial candidates")

# selecting our stars with the highest probability
high = p_mem >= 0.8

plt.scatter(
    phi1[candidate_indices][high],
    phi2[candidate_indices][high],
    s = 7,
    alpha = 0.9,
    color = "red",
    label = "Selected Stars")

plt.xlabel(r"$\phi_1$ (deg)")
plt.ylabel(r"$\phi_2$ (deg)")
plt.title("GD-1 Monte Carlo Candidate Selection")
plt.legend()
plt.grid(alpha = 0.2)
plt.tight_layout()
plt.show()
