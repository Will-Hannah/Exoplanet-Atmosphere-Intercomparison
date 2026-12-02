import numpy as np
import matplotlib.pyplot as plt

files = [
    ('sflux-wasp39-frances.txt', 'sflux-WASP39_Frances'),
    ('hnu_uv_wasp39.txt',    'hnu_uv_wasp39'),]

for file, label in files:
    wl, flux = np.loadtxt(file, skiprows=1, unpack=True)
    plt.plot(wl, flux, lw=1, label=label)

plt.yscale('log')
plt.xlabel('Wavelength (nm)')
plt.ylabel('Flux (erg cm$^{-2}$ s$^{-1}$ nm$^{-1}$)')
plt.legend()
plt.savefig('WASP39.png', dpi=150, bbox_inches='tight')
print('Saved WASP39.png')