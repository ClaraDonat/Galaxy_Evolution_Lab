#!/usr/bin/env python
# coding: utf-8

# In[19]:


import numpy as np
#import matplotlib.pyplot as plt
from astropy.table import Table
cosmos = Table.read('/Users/Laptop/Desktop/COSMOS2020_photometric_only.fits')


# In[20]:


len(cosmos)


# In[21]:


mask = np.where((cosmos['FLAG_HSC'] == 0) & (cosmos['FLAG_UVISTA'] == 0))
filtered_cosmos = cosmos[mask]
filtered_cosmos


# In[22]:


w=np.where((filtered_cosmos['CFHT_ustar_FLUX_AUTO']>0)&(filtered_cosmos['HSC_g_FLUX_AUTO']>0) & (filtered_cosmos['HSC_r_FLUX_AUTO']>0)
 &(filtered_cosmos['HSC_i_FLUX_AUTO']>0) &(filtered_cosmos['HSC_z_FLUX_AUTO']>0) &(filtered_cosmos['HSC_y_FLUX_AUTO']>0)
  & (filtered_cosmos['UVISTA_J_FLUX_AUTO']>0) & (filtered_cosmos['UVISTA_H_FLUX_AUTO']>0)
 & (filtered_cosmos['UVISTA_Ks_FLUX_AUTO']>0)  )
masked_cat_allbands = filtered_cosmos[w]
(masked_cat_allbands)


# In[23]:


#https://cosmos.astro.caltech.edu/page/filterset
HSC_z=np.loadtxt('/Users/Laptop/Downloads/HSC_z.txt')
HSC_y=np.loadtxt('/Users/Laptop/Downloads/HSC_y.txt')
HSC_i=np.loadtxt('/Users/Laptop/Downloads/HSC_i.txt')
g_HSC=np.loadtxt('/Users/Laptop/Downloads/g_HSC.txt')
r_HSC=np.loadtxt('/Users/Laptop/Downloads/r_HSC.txt')
u_CFHT=np.loadtxt('/Users/Laptop/Downloads/u_CFHT.txt')
UVISTA_J=np.loadtxt('/Users/Laptop/Downloads/UVISTA_J.txt')
h_vista=np.loadtxt('/Users/Laptop/Downloads/h_vista.txt')
k_vista=np.loadtxt('/Users/Laptop/Downloads/k_vista.txt')



# In[24]:


# 2. Pick 3 random galaxy indices
idx = [100000,20,30000, 40]#np.random.randint(0, len(filtered_cosmos), size=3)
print("Random galaxy indices:", idx)

# 3. Define your filter names (matching the column prefixes in your table)
filter_cols = [
    'CFHT_u_FLUX_AUTO',
    'HSC_g_FLUX_AUTO',
    'HSC_r_FLUX_AUTO',
    'HSC_i_FLUX_AUTO',
    'HSC_z_FLUX_AUTO',
    'UVISTA_Y_FLUX_AUTO',
    'UVISTA_J_FLUX_AUTO',
    'UVISTA_H_FLUX_AUTO',
    'UVISTA_Ks_FLUX_AUTO'
]

# 4. Build a (3 × 9) array where each row is one galaxy’s fluxes
gal_fluxes = np.array([
    [masked_cat_allbands[col][i] for col in filter_cols ]
    for i in idx
])
# 3. List of your _ERROR_ column names in the same order as the flux list
error_cols = [
    'CFHT_u_FLUXERR_AUTO',
    'HSC_g_FLUXERR_AUTO',
    'HSC_r_FLUXERR_AUTO',
    'HSC_i_FLUXERR_AUTO',
    'HSC_z_FLUXERR_AUTO',
    'UVISTA_Y_FLUXERR_AUTO',
    'UVISTA_J_FLUXERR_AUTO',
    'UVISTA_H_FLUXERR_AUTO',
    'UVISTA_Ks_FLUXERR_AUTO'
]

# 4. Build a (3 × 9) array of errors
err_gal_flux = np.array([
    [masked_cat_allbands[col][i] for col in error_cols ]
    for i in idx
])


# In[25]:


print(gal_fluxes[0][8])
print(gal_fluxes[1][8])
print(gal_fluxes[2][8])
print(gal_fluxes[3][8])
normalization=np.array([gal_fluxes[0][3], gal_fluxes[1][3],gal_fluxes[2][3], gal_fluxes[3][3]])
normalization_2=np.array([gal_fluxes[0][8], gal_fluxes[1][8],gal_fluxes[2][8],gal_fluxes[3][8]] )
gal_fluxes


# In[26]:


import matplotlib.pyplot as plt
# Dictionary of filter data
filters = {
    'u_CFHT':   u_CFHT,
    'g_HSC':    g_HSC,
    'r_HSC':    r_HSC,
    'HSC_i':    HSC_i,
    'HSC_y':    HSC_y,
    'HSC_z':    HSC_z,
    'UVISTA_J': UVISTA_J,
    'h_vista':  h_vista,
    'k_vista':  k_vista
}



plt.figure(figsize=(12, 6))   # width=12in, height=6in
for name, data in filters.items():
    wavelength, transmission = data.T
    plt.plot(wavelength, transmission, label=name)

plt.xlabel('Wavelength (Å)')
plt.ylabel('Transmission')
plt.title('Filter Transmission Curves')

# Place legend outside on the right
plt.legend(
    loc='upper left',               # anchor the legend’s corner
    bbox_to_anchor=(1.02, 1),       # x,y relative to the axes (1.02 = just to the right)
    borderaxespad=0,                # no padding between axes and legend
    frameon=False                   # optional: remove box around legend
)

# Expand the figure’s right margin so legend isn’t cut off
plt.tight_layout(rect=(0, 0, 0.85, 1))  # leave 15% of width on the right

plt.show()


# In[27]:


# Load filter curves
paths = {
    'u_CFHT':   r'C:\Users\Laptop\Downloads\u_CFHT.txt',
    'g_HSC':    r'C:\Users\Laptop\Downloads\g_HSC.txt',
    'r_HSC':    r'C:\Users\Laptop\Downloads\r_HSC.txt',
    'HSC_i':    r'C:\Users\Laptop\Downloads\HSC_i.txt',
    'HSC_y':    r'C:\Users\Laptop\Downloads\HSC_y.txt',
    'HSC_z':    r'C:\Users\Laptop\Downloads\HSC_z.txt',
    'UVISTA_J': r'C:\Users\Laptop\Downloads\UVISTA_J.txt',
    'h_vista':  r'C:\Users\Laptop\Downloads\h_vista.txt',
    'k_vista':  r'C:\Users\Laptop\Downloads\k_vista.txt'
}
filters = {}
midpoints = {}
max_wl = {} 
for name, path in paths.items():
    data = np.loadtxt(path)
    wl = data[:, 0]           # first column: wavelength
    transmission = data[:, 1] # second column: transmission
    filters[name] = (wl, transmission)
    idx = np.argmax(transmission)
    #midpoints[name] = np.abs((wl.max()-wl.min()  )) / 2
    max_wl[name]    = wl[idx]
# Print out the midpoint wavelengths
print("Filter midpoint wavelengths:")
for name, mp in max_wl.items():
    print(f"  {name:8s} -> {mp:.1f} Å")


# In[28]:


# (re‑use the midpoints dict you computed)
wavelengths = [
    max_wl['u_CFHT'],
    max_wl['g_HSC'],
    max_wl['r_HSC'],
    max_wl['HSC_i'],
    max_wl['HSC_y'],
    max_wl['HSC_z'],
    max_wl['UVISTA_J'],
    max_wl['h_vista'],
    max_wl['k_vista']
]

# Use your previously built arrays
# gal_fluxes: shape (3,9) from your filtered table
# err_gal_flux: shape (3,9)

plt.figure(figsize=(12, 6))
for j in range(4):
    plt.errorbar(
        wavelengths,
        gal_fluxes[j]/normalization[j], #normalized to the i band so that, since it's in the middle we see more if theree are star forming galaxies(left), or quiescient(right)
        yerr=err_gal_flux[j],
        fmt='-o',
        #linestyle='None',
        label=f'Galaxy {j+1}'
    )
#for name, (wavelength, transmission) in filters.items():
#    plt.plot(wavelength, transmission, label=name)

for name, data in filters.items():
    arr = np.vstack(data)       # shape (2, N)
    wavelength, transmission = arr
    plt.plot(wavelength, transmission)

#for name, data in filters.items():
#    wavelength, transmission = data.T
#    plt.plot(wavelength, transmission)
plt.xlabel('Wavelength (Å)')
plt.ylabel('Flux (AUTO)')
plt.title('Galaxy Flux vs. Filter Midpoint Wavelengths')
plt.legend()
plt.tight_layout()
plt.show()

plt.figure(figsize=(12, 6))
for j in range(4):
    plt.errorbar(
        wavelengths,
        gal_fluxes[j]/normalization_2[j], #normalized to the i band so that, since it's in the middle we see more if theree are star forming galaxies(left), or quiescient(right)
        yerr=err_gal_flux[j],
        fmt='-o',
        #linestyle='None',
        label=f'Galaxy {j+1}'
    )
#for name, (wavelength, transmission) in filters.items():
#    plt.plot(wavelength, transmission, label=name)

for name, data in filters.items():
    arr = np.vstack(data)       # shape (2, N)
    wavelength, transmission = arr
    plt.plot(wavelength, transmission)

#for name, data in filters.items():
#    wavelength, transmission = data.T
#    plt.plot(wavelength, transmission)
plt.xlabel('Wavelength (Å)')
plt.ylabel('Flux (AUTO)')
plt.title('Galaxy Flux vs. Filter Midpoint Wavelengths')
plt.legend()
plt.tight_layout()
plt.show()


# #REDSHIFT

# In[29]:


w=np.where(masked_cat_allbands['lp_type']==0)
masked_cat_allbands_galaxies = masked_cat_allbands[w]

#select only the entries which have reliable photometric z estimates

w_reliable=np.where((masked_cat_allbands_galaxies['CFHT_ustar_FLAGS']<=3)&(masked_cat_allbands_galaxies['HSC_g_FLAGS']<=3) & (masked_cat_allbands_galaxies['HSC_r_FLAGS']<=3)
 &(masked_cat_allbands_galaxies['HSC_i_FLAGS']<=3) &(masked_cat_allbands_galaxies['HSC_z_FLAGS']<=3) &(masked_cat_allbands_galaxies['HSC_y_FLAGS']<=3)
  & (masked_cat_allbands_galaxies['UVISTA_J_FLAGS']<=3) & (masked_cat_allbands_galaxies['UVISTA_H_FLAGS']<=3)
 & (masked_cat_allbands_galaxies['UVISTA_Ks_FLAGS']<=3))

masked_cat_allbands_reliable = masked_cat_allbands_galaxies[w_reliable]

w_mag=np.where((masked_cat_allbands_reliable['HSC_i_MAG_AUTO']<22.5))
#just i band
masked_cat_final = masked_cat_allbands_reliable [w_mag]

print(f"Got {len(masked_cat_final )} objects that are galaxies, reliable, and i<22.5")


# In[30]:


#histograms of redhifts
#plt.hist(cosmos['lp_zPDF'], label='Entire sample', histtype='step',bins=np.arange(0,5,0.1))
plt.hist(filtered_cosmos['lp_zPDF'], label='Entire sample', histtype='step',bins=np.arange(0,5,0.1))
plt.hist(masked_cat_allbands['lp_zPDF'], label=' F>0', histtype='step',bins=np.arange(0,5,0.1))
plt.hist(masked_cat_allbands_galaxies['lp_zPDF'], label='All galaxies', histtype='step',bins=np.arange(0,5,0.1))
plt.hist(masked_cat_allbands_reliable['lp_zPDF'], label='Reliable galaxies', histtype='step',bins=np.arange(0,5,0.1))
plt.hist(masked_cat_final['lp_zPDF'], label='Reliable galaxies with i <22.5', histtype='step',bins=np.arange(0,5,0.1))
plt.legend()
#only galaxies and reliable galaxies are exactly the same?


# In[31]:


#look into this
u_g = masked_cat_allbands['CFHT_ustar_MAG_AUTO'] - masked_cat_allbands['HSC_g_MAG_AUTO']
g_R = masked_cat_allbands['HSC_g_MAG_AUTO'] - masked_cat_allbands['HSC_r_MAG_AUTO']
r_i = masked_cat_allbands['HSC_r_MAG_AUTO'] - masked_cat_allbands['HSC_i_MAG_AUTO']
i_y = masked_cat_allbands['HSC_i_MAG_AUTO'] -masked_cat_allbands['HSC_y_MAG_AUTO']
y_z = masked_cat_allbands['HSC_y_MAG_AUTO'] - masked_cat_allbands['HSC_z_MAG_AUTO']
z_J = masked_cat_allbands['HSC_z_MAG_AUTO'] - masked_cat_allbands['UVISTA_J_MAG_AUTO']
J_h = masked_cat_allbands['UVISTA_J_MAG_AUTO'] - masked_cat_allbands['UVISTA_H_MAG_AUTO']
h_k = masked_cat_allbands['UVISTA_H_MAG_AUTO'] - masked_cat_allbands['UVISTA_Ks_MAG_AUTO']

u_g = np.asarray(u_g )
g_R  = np.asarray(g_R  )
r_i= np.asarray(r_i)
i_y = np.asarray(i_y)
y_z  = np.asarray(y_z )
z_J= np.asarray(z_J)
J_h = np.asarray(J_h  )
h_k= np.asarray(h_k)

u_g_gal = masked_cat_allbands_galaxies['CFHT_ustar_MAG_AUTO'] - masked_cat_allbands_galaxies['HSC_g_MAG_AUTO']
g_R_gal = masked_cat_allbands_galaxies['HSC_g_MAG_AUTO'] - masked_cat_allbands_galaxies['HSC_r_MAG_AUTO']
r_i_gal = masked_cat_allbands_galaxies['HSC_r_MAG_AUTO'] - masked_cat_allbands_galaxies['HSC_i_MAG_AUTO']
i_y_gal = masked_cat_allbands_galaxies['HSC_i_MAG_AUTO'] - masked_cat_allbands_galaxies['HSC_y_MAG_AUTO']
y_z_gal = masked_cat_allbands_galaxies['HSC_y_MAG_AUTO'] - masked_cat_allbands_galaxies['HSC_z_MAG_AUTO']
z_J_gal = masked_cat_allbands_galaxies['HSC_z_MAG_AUTO'] - masked_cat_allbands_galaxies['UVISTA_J_MAG_AUTO']
J_h_gal = masked_cat_allbands_galaxies['UVISTA_J_MAG_AUTO'] - masked_cat_allbands_galaxies['UVISTA_H_MAG_AUTO']
h_k_gal = masked_cat_allbands_galaxies['UVISTA_H_MAG_AUTO'] - masked_cat_allbands_galaxies['UVISTA_Ks_MAG_AUTO']

u_g_gal = np.asarray(u_g_gal )
g_R_gal  = np.asarray(g_R_gal  )
r_i_gal= np.asarray(r_i_gal)
i_y_gal = np.asarray(i_y_gal)
y_z_gal  = np.asarray(y_z_gal )
z_J_gal= np.asarray(z_J_gal)
J_h_gal = np.asarray(J_h_gal  )
h_k_gal= np.asarray(h_k_gal)



u_g_mag = masked_cat_final['CFHT_ustar_MAG_AUTO'] - masked_cat_final['HSC_g_MAG_AUTO']
g_R_mag = masked_cat_final['HSC_g_MAG_AUTO'] - masked_cat_final['HSC_r_MAG_AUTO']
r_i_mag = masked_cat_final['HSC_r_MAG_AUTO'] - masked_cat_final['HSC_i_MAG_AUTO']
i_y_mag = masked_cat_final['HSC_i_MAG_AUTO'] - masked_cat_final['HSC_y_MAG_AUTO']
y_z_mag = masked_cat_final['HSC_y_MAG_AUTO'] - masked_cat_final['HSC_z_MAG_AUTO']
z_J_mag = masked_cat_final['HSC_z_MAG_AUTO'] - masked_cat_final['UVISTA_J_MAG_AUTO']
J_h_mag = masked_cat_final['UVISTA_J_MAG_AUTO'] -masked_cat_final['UVISTA_H_MAG_AUTO']
h_k_mag = masked_cat_final['UVISTA_H_MAG_AUTO'] - masked_cat_final['UVISTA_Ks_MAG_AUTO']

u_g_mag = np.asarray(u_g_mag  )
g_R_mag   = np.asarray(g_R_mag   )
r_i_mag = np.asarray(r_i_mag )
i_y_mag  = np.asarray(i_y_mag )
y_z_mag   = np.asarray(y_z_mag )
z_J_mag = np.asarray(z_J_mag )
J_h_mag  = np.asarray(J_h_mag  )
h_k_mag = np.asarray(h_k_mag )


u_g_rel = masked_cat_allbands_reliable['CFHT_ustar_MAG_AUTO'] - masked_cat_allbands_reliable['HSC_g_MAG_AUTO']
g_R_rel = masked_cat_allbands_reliable['HSC_g_MAG_AUTO'] - masked_cat_allbands_reliable['HSC_r_MAG_AUTO']
r_i_rel = masked_cat_allbands_reliable['HSC_r_MAG_AUTO'] - masked_cat_allbands_reliable['HSC_i_MAG_AUTO']
i_y_rel = masked_cat_allbands_reliable['HSC_i_MAG_AUTO'] - masked_cat_allbands_reliable['HSC_y_MAG_AUTO']
y_z_rel = masked_cat_allbands_reliable['HSC_y_MAG_AUTO'] - masked_cat_allbands_reliable['HSC_z_MAG_AUTO']
z_J_rel = masked_cat_allbands_reliable['HSC_z_MAG_AUTO'] - masked_cat_allbands_reliable['UVISTA_J_MAG_AUTO']
J_h_rel = masked_cat_allbands_reliable['UVISTA_J_MAG_AUTO'] - masked_cat_allbands_reliable['UVISTA_H_MAG_AUTO']
h_k_rel = masked_cat_allbands_reliable['UVISTA_H_MAG_AUTO'] - masked_cat_allbands_reliable['UVISTA_Ks_MAG_AUTO']

u_g_rel = np.asarray(u_g_rel )
g_R_rel  = np.asarray(g_R_rel  )
r_i_rel= np.asarray(r_i_rel)
i_y_rel = np.asarray(i_y_rel)
y_z_rel  = np.asarray(y_z_rel)
z_J_rel= np.asarray(z_J_rel)
J_h_rel = np.asarray(J_h_rel  )
h_k_rel= np.asarray(h_k_rel)


# In[ ]:


import matplotlib.pyplot as plt

color_indices = {
    'u-g': (u_g, u_g_gal, u_g_mag, u_g_rel),
    'g-r': (g_R, g_R_gal, g_R_mag, g_R_rel),
    'r-i': (r_i, r_i_gal, r_i_mag, r_i_rel),
    'i-y': (i_y, i_y_gal, i_y_mag, i_y_rel),
    'y-z': (y_z, y_z_gal, y_z_mag, y_z_rel),
    'z-J': (z_J, z_J_gal, z_J_mag, z_J_rel),
    'J-H': (J_h, J_h_gal, J_h_mag, J_h_rel),
    'H-K': (h_k, h_k_gal, h_k_mag, h_k_rel)
}

labels = ['All bands', 'Galaxies', 'Final catalog', 'Reliable subset']

for name, datasets in color_indices.items():
    plt.figure()
    for data, label in zip(datasets, labels):
        plt.hist(data,  histtype='step', label=label, bins=np.arange(0,5,0.1))
    plt.title(f'Histogram of {name}')
    plt.xlabel(f'{name} [mag]')
    plt.ylabel('Counts')
    plt.legend()
    plt.tight_layout()
    plt.show()


# In[33]:


get_ipython().run_line_magic('pip', 'install corner')


# In[ ]:


import corner

color_indices = {
    'u-g': (u_g, u_g_gal, u_g_mag, u_g_rel),
    'g-r': (g_R, g_R_gal, g_R_mag, g_R_rel),
    'r-i': (r_i, r_i_gal, r_i_mag, r_i_rel),
    'i-y': (i_y, i_y_gal, i_y_mag, i_y_rel),
    'y-z': (y_z, y_z_gal, y_z_mag, y_z_rel),
    'z-J': (z_J, z_J_gal, z_J_mag, z_J_rel),
    'J-H': (J_h, J_h_gal, J_h_mag, J_h_rel),
    'H-K': (h_k, h_k_gal, h_k_mag, h_k_rel)
}
# The correct code is:
color_names = list(color_indices.keys())
total_catalog_arrays = [arrays[0] for arrays in color_indices.values()]
data = np.vstack(total_catalog_arrays).T#

rel_catalog_arrays = [arrays[3] for arrays in color_indices.values()]
data_rel = np.vstack(rel_catalog_arrays).T#

mag_catalog_arrays = [arrays[2] for arrays in color_indices.values()]
data_mag = np.vstack(mag_catalog_arrays).T#

gal_catalog_arrays = [arrays[1] for arrays in color_indices.values()]
data_gal = np.vstack(gal_catalog_arrays).T#

#Reliable_catalog = [arrays[3] for arrays in color_indices.values()]
#data_rel = np.vstack(final_catalog_arrays).T
# first plot the final catalog in blue
n_dim         = len(color_names)
#ranges        = [(0, 5)] *n_dim  # same 0–5 limits for every axis
fig = corner.corner(
    data,
    labels=color_names,
    color="C0",
    hist_kwargs={"density":True, "histtype":"step"},
    contour_kwargs={"colors":"C0"},
    show_titles=False
)


corner.corner(
    data_mag,
    fig=fig,
    color='red',
    hist_kwargs={"density": True, "histtype": "step"},
    contour_kwargs={"colors": 'red'},
    show_titles=False,
)

from matplotlib.lines import Line2D

legend_handles = [
    Line2D([0], [0], color="C0", lw=1, label="Initial catalog"),
    Line2D([0], [0], color="red", lw=1, label="Final catalog"),
]

# 4) Place the legend on the figure
fig.legend(
    handles=legend_handles,
    loc="upper center",      # 
    ncol=2,                  # number of columns in the legend
    frameon=False,           # no box around legend
    fontsize=22,
    title="Samples"
)


# #SECOND DAY

# In[ ]:


from astropy.table import Table

tbl = masked_cat_final   


keep = [
    'ID',
    'lp_zPDF',
    # CFHT u
    'CFHT_u_FLUX_AUTO', 'CFHT_u_FLUXERR_AUTO',
    # HSC g,r,i,z,Y → subaru.suprime
    'HSC_g_FLUX_AUTO', 'HSC_g_FLUXERR_AUTO',
    'HSC_r_FLUX_AUTO', 'HSC_r_FLUXERR_AUTO',
    'HSC_i_FLUX_AUTO', 'HSC_i_FLUXERR_AUTO',
    'HSC_z_FLUX_AUTO', 'HSC_z_FLUXERR_AUTO',
    'HSC_y_FLUX_AUTO', 'HSC_y_FLUXERR_AUTO',
    # UVISTA J,H,Ks
    'UVISTA_J_FLUX_AUTO', 'UVISTA_J_FLUXERR_AUTO',
    'UVISTA_H_FLUX_AUTO', 'UVISTA_H_FLUXERR_AUTO',
    'UVISTA_Ks_FLUX_AUTO', 'UVISTA_Ks_FLUXERR_AUTO',
]

newtab = tbl[keep].copy()
# 2) Rename them to the new notation:
newtab.rename_column('lp_zPDF',    'redshift')
newtab.rename_column('CFHT_u_FLUX_AUTO',    'cfht.megacam.u')
newtab.rename_column('CFHT_u_FLUXERR_AUTO', 'cfht.megacam.u_err')
# 2) Convert both to mJy
newtab['cfht.megacam.u']     *= 1e-3
newtab['cfht.megacam.u_err'] *= 1e-3


for band in ['g','r','i','z','y']:
    oldf  = f'HSC_{band}_FLUX_AUTO'
    older = f'HSC_{band}_FLUXERR_AUTO'

    if band == 'y':
        newf  = 'subaru.suprime.Y'
        newer = 'subaru.suprime.Y_err'
    else:
        newf  = f'subaru.suprime.{band}'
        newer = f'subaru.suprime.{band}_err'

    newtab.rename_column(oldf,  newf)
    newtab.rename_column(older, newer)

    # 2) convert those renamed columns µJy → mJy
    newtab[newf]  *= 1e-3
    newtab[newer] *= 1e-3

# 3) Convert the UVISTA µJy → mJy:
for band in ['J','H','Ks']:
    oldf = f'UVISTA_{band}_FLUX_AUTO'
    older = f'UVISTA_{band}_FLUXERR_AUTO'
    newf = f'paranal.vircam.{band}'
    newer = f'paranal.vircam.{band}_err'
    # copy & convert
    newtab[newf]  = newtab[oldf]  * 1e-3
    newtab[newer] = newtab[older] * 1e-3
    # then drop the old µJy columns
    newtab.remove_columns([oldf, older])

# Number of rows:
N = len(newtab)

newtab['ID'] = np.arange(N, dtype=int)

desired_order = [
    'ID', 'redshift',
    'cfht.megacam.u', 'cfht.megacam.u_err',
    'subaru.suprime.g', 'subaru.suprime.g_err',
    'subaru.suprime.r', 'subaru.suprime.r_err',
    'subaru.suprime.i', 'subaru.suprime.i_err',
    'subaru.suprime.z', 'subaru.suprime.z_err',
    'subaru.suprime.Y', 'subaru.suprime.Y_err',
    'paranal.vircam.J', 'paranal.vircam.J_err',
    'paranal.vircam.H', 'paranal.vircam.H_err',
    'paranal.vircam.Ks','paranal.vircam.Ks_err'
]
newtab = newtab[desired_order]
print(newtab[:10])
print(len(newtab))


# In[36]:


newtab.write(r'C:\Users\Laptop\Downloads\final_catalog.txt',
             format='ascii',
             delimiter=' ',
             overwrite=True)


# In[37]:


chi_square_del=np.array([0.59, 0.71, 0.82, 0.47, 0.44, 0.68, 0.31, 0.46, 0.21, 0.59])
chi_square_delbq=np.array([30, 12, 22, 18, 17, 3.8, 16, 23, 22, 10 ])
chi_square_exp= np.array([66, 42, 5.3, 19, 3.3, 9.1, 2.8, 34, 6.8, 87])
chi_square_per= np.array([1.2, 5.7, 80, 22, 15, 1.8, 0.85, 0.96, 53, 1.1])

datasets = {
    
    'sfhdelayedbq': chi_square_delbq,
    'sfh2exp': chi_square_exp,
    'sfhperiodic': chi_square_per, 
    'sfhdelayed': chi_square_del,
}

plt.figure()
for name, data in datasets.items():
    plt.hist(data, histtype='step', bins=40, alpha=0.6, label=name)
plt.title('Overlayed Histograms of All Chi-Square Datasets')
plt.xlabel('Chi-Square Value')
plt.ylabel('Frequency')
plt.legend()
plt.show()

plt.figure()
plt.hist(chi_square_del,  bins=5,  label=name)
plt.title('Histogram sfhdelayed dataset')
plt.xlabel('Chi-Square Value')
plt.ylabel('Frequency')
plt.legend()
plt.show()


# In[38]:


# Load filter curves
# Make sure to either:
#  • Escape each backslash: \\  
#  • Or use a raw‐string literal: r"…"
path = r"C:\Users\Laptop\Downloads\results.txt"
with open(path, 'r', encoding='utf-8') as f:
    text = f.read()
print(text)


# In[ ]:


import numpy as np
filepath = r"C:\Users\Laptop\Downloads\results.txt"

with open(filepath, 'r', encoding='ascii') as f:
    lines = f.readlines()

# Strip and split lines
lines = [line.strip() for line in lines if line.strip()]
headers = lines[0].split()  # assumes first line is header

# Find index of desired columns
i_rate = headers.index("bayes.sfh.sfr10Myrs")
i_M = headers.index("bayes.stellar.m_star")
i_z = headers.index("best.universe.redshift")
i_t=headers.index("best.universe.age") 

# Extract values
rate_vals = []
M_vals = []
z_vals = []
t_vals = []

for line in lines[1:]:  # skip header
    fields = line.split()
    rate_vals.append(fields[i_rate])
    M_vals.append(fields[i_M])
    z_vals.append(fields[i_z])
    t_vals.append(fields[i_t])


sSFR = [float(c1) / float(c2) for c1, c2 in zip(rate_vals, M_vals)]

sSFR=np.array(sSFR)
SFR= np.array(rate_vals, dtype=float)
Mstar= np.array(M_vals, dtype=float)
z = np.array(z_vals, dtype=float)
t = np.array(t_vals, dtype=float)


# In[40]:


# create boolean masks
mask_low  = np.log10(sSFR) <- 10.5
mask_high = np.log10(sSFR) >= -10.5

# split out the two samples
sSFR_low  = sSFR[mask_low]
sSFR_high = sSFR[mask_high]
t_high = t[mask_high]
z_high = z[mask_high]
print("sSFR_low:", len(sSFR_low))
print("sSFR_high:", len(sSFR_high))


# In[41]:


import numpy as np
import matplotlib.pyplot as plt

M = np.array(M_vals, dtype=float)
S = np.array(rate_vals, dtype=float)

# 1) Transform to log10
logM = np.log10(M)
logS = np.log10(S)

# 2) Make a fresh figure
plt.figure(figsize=(7, 6))

# 3) Scatter the points
#plt.scatter(logM, logS, alpha=0.6, s=30)
plt.scatter(logM[mask_low],  logS[mask_low],  alpha=0.6, s=30, c='red',label='Quiscent')
plt.scatter(logM[mask_high], logS[mask_high], alpha=0.6, s=30, c='blue',label='Star forming')
# plt.scatter(M, S, alpha=0.6, s=30)
# plt.xscale('log')
# plt.yscale('log')

plt.grid(True, which='both', linestyle='--', linewidth=0.5)
plt.xlabel(r'$\log_{10}(M_\star / M_\odot)$')
plt.ylabel(r'$\log_{10}(\mathrm{SFR}\,/\,M_\odot\,\mathrm{yr}^{-1})$')
plt.title('Stellar Mass–SFR Plane by sSFR Group')
plt.legend()
plt.tight_layout()
plt.show()


# In[ ]:





# In[42]:


import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
from astropy.cosmology import Planck18 as cosmo
import matplotlib.pyplot as plt

num_bins=5

z_bins, bin_edges = pd.qcut(
    z_high,
    q=num_bins,
    labels=False,
    retbins=True
)

# print bins with edges and number of objects per bin:
for i in range(num_bins):
    print(f"Bin {i}: {np.sum(z_bins == i)} galaxies")


# In[43]:


import matplotlib.pyplot as plt
import numpy as np

M = logM[mask_high]#array of log10 stellar masses
# t_high = array of cosmic times for galaxies (in Gyr)
Y = logS[mask_high]#array of log10 SFRs
# z_bins = array of bin indices per galaxy
# bin_edges = edges of redshift bins
# num_bins = number of bins

# Stack all data together for global fit
X_all = (M, t_high)
Y_all = Y
plt.figure(figsize=(8,6))
cmap = plt.cm.viridis(np.linspace(0,1,num_bins))

# loop from lowest-z bin (0) to highest (num_bins-1)
for b in range(num_bins):
    sel = (z_bins == b)
    plt.scatter(
        M[sel], Y[sel],
        s=30, alpha=0.6,
        color=cmap[b],
        label=f'Bin {b}: {bin_edges[b]:.2f}≤z<{bin_edges[b+1]:.2f}'
    )

plt.xlabel(r'$\log_{10}(M_\star/M_\odot)$')
plt.ylabel(r'$\log_{10}(\mathrm{SFR}/M_\odot\,\mathrm{yr}^{-1})$')
plt.title('SF Galaxies by Increasing Redshift Bin')
plt.legend(loc='best', fontsize='small', ncol=2)
plt.grid(ls='--', alpha=0.4)
plt.tight_layout()
plt.show()


# In[ ]:


def sfms_model(X, a0, a1, b0, b1, b2):
    M_star, t = X
    return a0*t + a1*M_star*t + b0 + b1*M_star + b2*M_star**2



p0 = [0.2, -0.034, -26.134, 4.722, -0.1952]

# Fit all data at once 
popt, pcov = curve_fit(sfms_model, X_all, Y_all, p0=p0)
perr = np.sqrt(np.diag(pcov))

print("Global fit parameters:")
param_names = ['a0', 'a1', 'b0', 'b1', 'b2']
for name, val, err in zip(param_names, popt, perr):
    print(f"{name} = {val:.6f} ± {err:.6f}")

plt.figure(figsize=(8, 6))

cmap_scatter = plt.cm.viridis(np.linspace(0, 1, num_bins))
cmap_fit = plt.cm.plasma(np.linspace(0, 1, num_bins))

for b in range(num_bins):
    sel = (z_bins == b)
    M_bin = M[sel]
    Y_bin = Y[sel]
    t_bin = t_high[sel]

    # Scatter plot of data points in this bin
    plt.scatter(
        M_bin, Y_bin ,
        s=20, alpha=0.5,
        color=cmap_scatter[b],
        label=f'Bin {b}: {bin_edges[b]:.2f} ≤ z < {bin_edges[b+1]:.2f}'
    )

    # Median cosmic time in this bin for plotting fit
    t_med = np.median(t_bin)#Myr

    # Create smooth M_star values for fit curve
    M_plot = np.linspace(8, 12, 100)
    t_plot = np.full_like(M_plot, t_med)

    # Calculate fit curve at median t
    Y_fit = sfms_model((M_plot, t_plot), *popt)

    t_med = np.median(t_bin)*10**(-3)#Gyr


    plt.plot(
        M_plot, Y_fit,
        color=cmap_fit[b],
        lw=2,
        label=f'Fit z-bin {b}, median t={t_med:.2f} Gyr'
    )

plt.xlabel(r'$\log_{10}(M_\star / M_\odot)$')
plt.ylabel(r'$\log_{10}(\mathrm{SFR} / M_\odot\,\mathrm{yr}^{-1})$')
plt.xlim(8, 12)
#plt.ylim(-5, 4)
plt.title('SF Galaxies and Global SFMS Fit per Redshift Bin')
plt.legend(loc='best', fontsize='small', ncol=2)
plt.grid(ls='--', alpha=0.4)
plt.tight_layout()
plt.show()


    


# In[ ]:


#second fit 
def sfms_model(X, a0, a1, b0, b1, b2):
    M_star, t = X
    return a0*t + a1*M_star*t + b0 + b1*M_star + b2*M_star**2


p0 = [0.2, -0.034, -26.134, 4.722, -0.1952]

# Fit all data at once 
popt, pcov = curve_fit(sfms_model, X_all, Y_all, p0=p0)
perr = np.sqrt(np.diag(pcov))

print("Global fit parameters:")
param_names = ['a0', 'a1', 'b0', 'b1', 'b2']
for name, val, err in zip(param_names, popt, perr):
    print(f"{name} = {val:.6f} ± {err:.6f}")

plt.figure(figsize=(8, 6))

cmap_scatter = plt.cm.viridis(np.linspace(0, 1, num_bins))
cmap_fit = plt.cm.plasma(np.linspace(0, 1, num_bins))

for b in range(num_bins):
    sel = (z_bins == b)
    M_bin = M[sel]
    Y_bin = Y[sel]
    t_bin = t_high[sel]

    # Scatter plot of data points in this bin
    plt.scatter(
        M_bin, Y_bin + b*(0.4),
        s=20, alpha=0.5,
        color=cmap_scatter[b],
        label=f'Bin {b}: {bin_edges[b]:.2f} ≤ z < {bin_edges[b+1]:.2f}'
    )

    # Median cosmic time in this bin for plotting fit
    t_med = np.median(t_bin)

    M_plot = np.linspace(8, 12, 100)
    t_plot = np.full_like(M_plot, t_med)

    Y_fit = sfms_model((M_plot, t_plot), *popt)

    t_med = np.median(t_bin)*10**(-3)


    plt.plot(
        M_plot, Y_fit+ b*(0.4),
        color=cmap_fit[b],
        lw=2,
        label=f'Fit z-bin {b}, median t={t_med:.2f} Gyr'
    )

plt.xlabel(r'$\log_{10}(M_\star / M_\odot)$')
plt.ylabel(r'$\log_{10}(\mathrm{SFR} / M_\odot\,\mathrm{yr}^{-1})$')
plt.xlim(8, 12)
#plt.ylim(-5, 4)
plt.title('SF Galaxies and Global SFMS Fit per Redshift Bin')
plt.legend(loc='best', fontsize='small', ncol=2)
plt.grid(ls='--', alpha=0.4)
plt.tight_layout()
plt.show()


    


# In[46]:


#second fit 
# Define your mass limits
M_min, M_max = 8.5, 12.0

# Build the mask
mass_mask = (M >= M_min) & (M <= M_max)

# Apply it to all your arrays
M_masked      = M[mass_mask]
t_masked      = t_high[mass_mask]
Y_masked      = Y[mass_mask]
z_bins_masked = z_bins[mass_mask]    # if you need redshift‐bin info too

# Now stack for the global fit
X_all = (M_masked, t_masked)
Y_all = Y_masked

print(f"Kept {len(M_masked)} galaxies with  {M_min} ≤ log(M) ≤ {M_max}")

# Fit all data at once 
popt, pcov = curve_fit(sfms_model, X_all, Y_all, p0=p0)
perr = np.sqrt(np.diag(pcov))

print("Global fit parameters:")
param_names = ['a0', 'a1', 'b0', 'b1', 'b2']
for name, val, err in zip(param_names, popt, perr):
    print(f"{name} = {val:.6f} ± {err:.6f}")

# Now plot data + fits per bin using median t in each bin
plt.figure(figsize=(8, 6))

cmap_scatter = plt.cm.viridis(np.linspace(0, 1, num_bins))
cmap_fit = plt.cm.plasma(np.linspace(0, 1, num_bins))

for b in range(num_bins):
    sel = (z_bins == b)
    M_bin = M[sel]
    Y_bin = Y[sel]
    t_bin = t_high[sel]

    # Scatter plot of data points in this bin
    plt.scatter(
        M_bin, Y_bin,
        s=20, alpha=0.5,
        color=cmap_scatter[b],
        label=f'Bin {b}: {bin_edges[b]:.2f} ≤ z < {bin_edges[b+1]:.2f}'
    )

    # Median cosmic time in this bin for plotting fit
    t_med = np.median(t_bin)

    # Create smooth M_star values for fit curve
    M_plot = np.linspace(8, 12, 100)
    t_plot = np.full_like(M_plot, t_med)

    # Calculate fit curve at median t
    Y_fit = sfms_model((M_plot, t_plot), *popt)

    t_med = np.median(t_bin)*10**(-3)


    plt.plot(
        M_plot, Y_fit,
        color=cmap_fit[b],
        lw=2,
        label=f'Fit z-bin {b}, median t={t_med:.2f} Gyr'
    )

plt.xlabel(r'$\log_{10}(M_\star / M_\odot)$')
plt.ylabel(r'$\log_{10}(\mathrm{SFR} / M_\odot\,\mathrm{yr}^{-1})$')
plt.xlim(9, 11.5)
plt.ylim(-5, 4)
plt.title('SF Galaxies and Global SFMS Fit per Redshift Bin')
plt.legend(loc='best', fontsize='small', ncol=2)
plt.grid(ls='--', alpha=0.4)
plt.tight_layout()
plt.show()


    


# In[47]:


plt.figure(figsize=(8, 6))
colors = plt.cm.viridis(np.linspace(0, 1, num_bins))
for b in range(num_bins):
    sel = (z_bins == b)
    M_bin = M[sel]
    Y_bin = Y[sel]
    t_bin = t_high[sel]

    # Median cosmic time in this bin for plotting fit
    t_med = np.median(t_bin)

    # Create smooth M_star values for fit curve
    M_plot = M_bin#np.linspace(8, 12, len(M_bin))
    t_plot = np.full_like(M_plot, t_med)

    # Calculate fit curve at median t
    Y_fit = sfms_model((M_plot, t_plot), *popt)
    residual= Y_bin - Y_fit
    plt.scatter(M_bin, residual, s=20, alpha=0.6, color=colors[b], label=f'Bin {b}')

plt.axhline(0, color='r', linestyle='--', label='Perfect Fit')
plt.xlabel(r'$\log_{10}(M_\star / M_\odot)$')
plt.ylabel(r'$\log_{10}(\mathrm{SFR}_{\mathrm{MS}} / \mathrm{SFR}_*)$')
plt.title('Residuals per Redshift Bin')
plt.legend(fontsize='small')
plt.grid(True)
plt.tight_layout()
plt.show()


# In[ ]:


import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
from astropy.cosmology import Planck18 as cosmo
import matplotlib.pyplot as plt
#fitting each bin separately!

# colors
cmap_scatter = plt.cm.viridis(np.linspace(0,1,num_bins))
cmap_fit     = plt.cm.plasma(np.linspace(0,1,num_bins))

plt.figure(figsize=(9,6))

for b in range(num_bins):
    sel = (z_bins == b)
    M_bin = M[sel]
    Y_bin = Y[sel]
    t_bin = t_high[sel]
    
    # skip empty bins
    if len(M_bin)<5:
        continue
    
    X_bin = (M_bin, t_bin)
    p0 = [0.2, -0.034, -26.134, 4.722, -0.1952]
    
    try:
        popt, pcov = curve_fit(sfms_model, X_bin, Y_bin, p0=p0)
        perr = np.sqrt(np.diag(pcov))
    except RuntimeError:
        print(f"Bin {b}: fit failed (too few or degenerate).")
        continue
        # --- Print fit parameters ---
    print(f"\nBin {b} (z ∈ [{bin_edges[b]:.2f}, {bin_edges[b+1]:.2f})):")
    for name, val, err in zip(param_names, popt, perr):
        print(f"  {name} = {val:.5f} ± {err:.5f}")
    
    # 2) Scatter data
    plt.scatter(
        M_bin, Y_bin,
        s=25, alpha=0.5,
        color=cmap_scatter[b],
        label=f'Bin {b}: {bin_edges[b]:.2f}≤z<{bin_edges[b+1]:.2f}'
    )
    
    # 3) Plot this bin's fit
    #    Use the actual M-range of this bin for plotting
    M_plot = np.linspace(M_bin.min(), M_bin.max(), 100)
    #    Either fix t = median(t_bin) for a clean 1D curve:
    t_med  = np.median(t_bin)
    t_plot = np.full_like(M_plot, t_med)
    Y_fit  = sfms_model((M_plot, t_plot), *popt)
    
    plt.plot(
        M_plot, Y_fit,
        color=cmap_fit[b],
        lw=2,
        label=(
          f'Fit bin {b}, t_med={t_med:.2f} Gyr\n'
        
        )
    )

# finalize
plt.xlabel(r'$\log_{10}(M_\star / M_\odot)$')
plt.ylabel(r'$\log_{10}(\mathrm{SFR}/M_\odot\,\mathrm{yr}^{-1})$')
plt.title('Per‐Bin SFMS Fits')
plt.legend(loc='best', fontsize='small', ncol=2)
plt.grid(ls='--', alpha=0.4)
plt.tight_layout()
plt.show()


# In[51]:


pip install nbconvert

