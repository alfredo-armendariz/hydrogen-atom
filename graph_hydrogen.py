## ______________________________________________________________________________
#import numpy as np
#import matplotlib.pyplot as plt
#from scipy.interpolate import griddata
#
## Load spherical coordinate data
#data = np.loadtxt("density.dat")
##r, theta, phi, prob = data[:,0], data[:,1], data[:,2], data[:,3]
#x, y, z, prob = data[:,0], data[:,1], data[:,2], data[:,3]
#
## Convert to Cartesian coordinates
##x = r * np.sin(theta) * np.cos(phi)
##y = r * np.sin(theta) * np.sin(phi)
##z = r * np.cos(theta)
#
## Select points near Y=0 plane (φ≈0 or φ≈π)
#threshold = 5 # Adjust based on your data density
##threshold = 0.05 * np.max(r) # Adjust based on your data density
#mask = np.abs(y) < threshold
##mask_y = np.abs(y) < threshold
#
## Region [x,z]
##x_min, x_max = -50, 50
##z_min, z_max = -50, 50
##mask_region = (x >= x_min) & (x <= x_max) & (z >= z_min) & (z <= z_max)
#
## Combine masks
##mask = mask_y & mask_region
##mask = mask_y
#
## Get the XZ slice
#x_slice = x[mask]
#z_slice = z[mask]
#prob_slice = prob[mask]
#
## Create interpolation grid
#grid_size = 500
#xi = np.linspace(np.min(x_slice), np.max(x_slice), grid_size)
#zi = np.linspace(np.min(z_slice), np.max(z_slice), grid_size)
##xi = np.linspace(x_min, x_max, grid_size)
##zi = np.linspace(z_min, z_max, grid_size)
#Xi, Zi = np.meshgrid(xi, zi)
#
## Interpolate the probability density
## Use 'linear' if 'cubic' produces artifacts
#Prob_interp = griddata((x_slice, z_slice), prob_slice, (Xi, Zi), method='linear')
#
## Plot settings
#plt.figure(figsize=(10, 8))
#img = plt.imshow(Prob_interp,
#                 #extent=[x_min, x_max,
#                 #        z_min, z_max],
#                 extent=[np.min(x_slice), np.max(x_slice),
#                         np.min(z_slice), np.max(z_slice)],
#                 origin='lower',
#                 cmap='inferno')#,
#                 #aspect='equal')  # Keep aspect ratio equal for proper circles
#
## Add colorbar
#cbar = plt.colorbar(img)
#cbar.set_label('Probability Density', rotation=270, labelpad=20)
#
## Labels and title
#plt.xlabel('X (a.u.)', fontsize=12)
#plt.ylabel('Z (a.u.)', fontsize=12)
#plt.title('Probability Density in XZ Plane (Y≈0)', fontsize=14)
#
## Optional: Add radial grid lines
##r_max = np.max(r)
##for rad in np.linspace(0, r_max, 5):
##    circle = plt.Circle((0, 0), rad, color='white', fill=False, alpha=0.3)
##    plt.gca().add_patch(circle)
#
#plt.tight_layout()
#plt.show()


import numpy as np
import matplotlib.pyplot as plt

# Cargar datos #########################
data = np.loadtxt("density.dat")
x, y, z, prob = data[:,0], data[:,1], data[:,2], data[:,3]

# Seleccionar puntos en el plano Y=0
threshold = 0.5  # Define el grosor del corte
mask = np.abs(y) < threshold
x_2d, z_2d, prob_2d = x[mask], z[mask], prob[mask]

# Crear una cuadrícula estructurada
grid_size = 300  # Tamaño de la malla
x_lin = np.linspace(np.min(x_2d), np.max(x_2d), grid_size)
z_lin = np.linspace(np.min(z_2d), np.max(z_2d), grid_size)
X, Z = np.meshgrid(x_lin, z_lin)

# Interpolación de probabilidad en la cuadrícula
from scipy.interpolate import griddata
Y = griddata((x_2d, z_2d), np.sqrt(prob_2d), (X, Z), method='cubic')

# Graficar usando imshow
plt.figure(figsize=(8, 6))
plt.imshow(Y, extent=[np.min(x_2d), np.max(x_2d), np.min(z_2d), np.max(z_2d)], origin='lower', cmap='inferno')
plt.colorbar(label="Densidad de probabilidad")

# Etiquetas
plt.xlabel("X")
plt.ylabel("Z")
plt.title("Densidad de probabilidad en el plano XZ (Y ≈ 0)")

plt.show()
