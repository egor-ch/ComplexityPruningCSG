import numpy as np
import matplotlib.pyplot as plt
from skimage import measure

# --- Define Sample SDFs ---

def sdf_sphere(x, y, z, center_x, center_y, center_z, radius):
    """
    Signed Distance Function for a sphere.
    """
    return np.sqrt((x - center_x)**2 + (y - center_y)**2 + (z - center_z)**2) - radius

def sdf_torus(x, y, z, R, r):
    """
    Signed Distance Function for a torus.
    R is the major radius (distance from center of tube to center of torus),
    r is the minor radius (radius of the tube).
    """
    q_xz = np.sqrt(x**2 + z**2) - R
    return np.sqrt(q_xz**2 + y**2) - r

def sdf_box(x, y, z, center_x, center_y, center_z, size_x, size_y, size_z):
    """
    Signed Distance Function for an axis-aligned box.
    """
    dx = np.abs(x - center_x) - size_x / 2.0
    dy = np.abs(y - center_y) - size_y / 2.0
    dz = np.abs(z - center_z) - size_z / 2.0
    
    d_inside = np.minimum(np.maximum(dx, np.maximum(dy, dz)), 0.0)
    d_outside = np.linalg.norm(np.maximum([dx, dy, dz], 0.0), axis=0) # L2 norm for corners
    
    return d_outside + d_inside


# --- 2D Visualization ---

def visualize_sdf_2d(sdf_func_2d, levels=[0.0], x_range=(-2, 2), y_range=(-2, 2), resolution=100):
    """
    Visualizes isolevels of a 2D SDF.

    Args:
        sdf_func_2d (callable): A function that takes x, y and returns the SDF value.
        levels (list, optional): List of isolevels to plot. Defaults to [0.0].
        x_range (tuple, optional): Range for x-axis. Defaults to (-2, 2).
        y_range (tuple, optional): Range for y-axis. Defaults to (-2, 2).
        resolution (int, optional): Number of points in each dimension. Defaults to 100.
    """
    x = np.linspace(x_range[0], x_range[1], resolution)
    y = np.linspace(y_range[0], y_range[1], resolution)
    X, Y = np.meshgrid(x, y)
    
    Z = sdf_func_2d(X, Y)

    plt.figure(figsize=(8, 6))
    contour = plt.contour(X, Y, Z, levels=0, colors='k')
    plt.clabel(contour, inline=True, fontsize=8)
    plt.contourf(X, Y, Z, levels=50, cmap='viridis', alpha=0.5) # Add a filled contour for context
    plt.colorbar(label='SDF Value')
    plt.title(f'2D Isolevels of SDF (Level={levels})')
    plt.xlabel('X')
    plt.ylabel('Y')
    plt.axhline(0, color='black', lw=0.5)
    plt.axvline(0, color='black', lw=0.5)
    plt.grid(True, linestyle='--', alpha=0.7)
    plt.gca().set_aspect('equal', adjustable='box')
    plt.show()

# --- 3D Visualization ---

def visualize_sdf_3d(sdf_func_3d, level=0.0, x_range=(-2, 2), y_range=(-2, 2), z_range=(-2, 2), resolution=50):
    """
    Visualizes the isosurface of a 3D SDF using marching cubes.

    Args:
        sdf_func_3d (callable): A function that takes x, y, z and returns the SDF value.
        level (float, optional): The isolevel to extract the surface from. Defaults to 0.0.
        x_range (tuple, optional): Range for x-axis. Defaults to (-2, 2).
        y_range (tuple, optional): Range for y-axis. Defaults to (-2, 2).
        z_range (tuple, optional): Range for z-axis. Defaults to (-2, 2).
        resolution (int, optional): Number of points in each dimension. Defaults to 50.
                                     Higher values give smoother surfaces but are slower.
    """
    x = np.linspace(x_range[0], x_range[1], resolution)
    y = np.linspace(y_range[0], y_range[1], resolution)
    z = np.linspace(z_range[0], z_range[1], resolution)
    
    X, Y, Z = np.meshgrid(x, y, z, indexing='ij') # Use 'ij' indexing for consistency
    
    volume_data = sdf_func_3d(X, Y, Z)

    try:
        # Marching cubes algorithm to extract the isosurface
        verts, faces, normals, values = measure.marching_cubes(volume_data, level=level,
                                                               spacing=((x_range[1]-x_range[0])/resolution,
                                                                        (y_range[1]-y_range[0])/resolution,
                                                                        (z_range[1]-z_range[0])/resolution))
        # Adjust vertex positions to match the original coordinate system
        verts[:, 0] = verts[:, 0] * ((x_range[1]-x_range[0])/resolution) + x_range[0]
        verts[:, 1] = verts[:, 1] * ((y_range[1]-y_range[0])/resolution) + y_range[0]
        verts[:, 2] = verts[:, 2] * ((z_range[1]-z_range[0])/resolution) + z_range[0]


    except ValueError as e:
        print(f"Marching cubes failed: {e}. This might happen if the isosurface is not found or is degenerate.")
        print("Try adjusting the level, range, or resolution.")
        return

    if len(verts) == 0 or len(faces) == 0:
        print(f"No surface found at level {level}. Try a different level or expand the domain.")
        return

    # Plotting the 3D isosurface
    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_subplot(111, projection='3d')

    # Plot the surface
    mesh = ax.plot_trisurf(verts[:, 0], verts[:, 1], faces, verts[:, 2],
                           cmap='viridis', lw=0.1, alpha=0.8) # 'Spectral' or 'coolwarm' are also good cmaps
    
    # You can color the mesh by the SDF values at the vertices if desired
    # mesh.set_array(values) # `values` from marching_cubes are sdf values at vertices
    # fig.colorbar(mesh, ax=ax, label='SDF Value at Vertex')


    ax.set_xlabel('X')
    ax.set_ylabel('Y')
    ax.set_zlabel('Z')
    ax.set_title(f'3D Isosurface of SDF (Level={level})')

    # Set aspect ratio to be equal
    ax.set_box_aspect([np.ptp(ax.get_xlim()), np.ptp(ax.get_ylim()), np.ptp(ax.get_zlim())])


    plt.show()


# --- Example Usage ---

if __name__ == "__main__":
    # --- 2D Example: A Circle (slice of a sphere SDF) ---
    print("Visualizing 2D SDF (Circle)...")
    # Define a 2D SDF (e.g., a circle, which is a slice of a sphere at z=0)
    def sdf_circle_2d(x, y, cx=0, cy=0, r=1.0):
        return np.sqrt((x - cx)**2 + (y - cy)**2) - r
    
    def sdf_subtr_circles(x, y):
        return np.maximum(sdf_circle_2d(x, y), -2*sdf_circle_2d(x, y, 2.5, 0, 1))
        
    # You can pass parameters to the sdf_func_2d using lambda or functools.partial
    visualize_sdf_2d(lambda x, y: sdf_subtr_circles(x, y),
                       levels=[0.0, 0.5, -0.5],  # Show the 0-isolevel and some others
                       x_range=(-2, 3),
                       y_range=(-2, 2),
                       resolution=500)

    # # --- 3D Example 1: Sphere ---
    # print("\nVisualizing 3D SDF (Sphere)...")
    # # Parameters for the sphere SDF
    # sphere_center_x, sphere_center_y, sphere_center_z = 0.5, 0.0, 0.0
    # sphere_radius = 1.0
    
    # # Create a lambda function to pass the sphere parameters to the sdf_sphere function
    # sphere_sdf_func = lambda x, y, z: sdf_sphere(x, y, z,
    #                                              sphere_center_x, sphere_center_y, sphere_center_z,
    #                                              sphere_radius)
    
    # visualize_sdf_3d(sphere_sdf_func,
    #                  level=0.0, # The 0-isolevel defines the surface
    #                  x_range=(-1, 2),
    #                  y_range=(-1.5, 1.5),
    #                  z_range=(-1.5, 1.5),
    #                  resolution=40) # Increase for smoother surface

    # # --- 3D Example 2: Torus ---
    # print("\nVisualizing 3D SDF (Torus)...")
    # # Parameters for the torus SDF
    # torus_R = 1.0  # Major radius
    # torus_r = 0.4  # Minor radius

    # torus_sdf_func = lambda x, y, z: sdf_torus(x, y, z, torus_R, torus_r)

    # visualize_sdf_3d(torus_sdf_func,
    #                  level=0.0,
    #                  x_range=(-2, 2),
    #                  y_range=(-2, 2),
    #                  z_range=(-1, 1),
    #                  resolution=60) # Torus might need higher resolution

    # # --- 3D Example 3: Box ---
    # print("\nVisualizing 3D SDF (Box)...")
    # # Parameters for the box SDF
    # box_center_x, box_center_y, box_center_z = 0.0, 0.0, 0.0
    # box_size_x, box_size_y, box_size_z = 1.5, 1.0, 0.8

    # box_sdf_func = lambda x, y, z: sdf_box(x, y, z,
    #                                        box_center_x, box_center_y, box_center_z,
    #                                        box_size_x, box_size_y, box_size_z)

    # visualize_sdf_3d(box_sdf_func,
    #                  level=0.0,
    #                  x_range=(-1.5, 1.5),
    #                  y_range=(-1.5, 1.5),
    #                  z_range=(-1.5, 1.5),
    #                  resolution=40)


    # --- Example of how to use a custom SDF ---
    # print("\nVisualizing Custom 3D SDF...")
    # def my_custom_sdf(x, y, z):
    #     # Combine shapes: a sphere minus a smaller sphere (a hollow shell)
    #     sdf_outer_sphere = sdf_sphere(x, y, z, 0, 0, 0, 1.5)
    #     sdf_inner_sphere = sdf_sphere(x, y, z, 0, 0, 0, 1.0)
    #     # Intersection (max) for the inner void, then difference (max(sdf1, -sdf2))
    #     return np.maximum(sdf_outer_sphere, -sdf_inner_sphere)


    # visualize_sdf_3d(my_custom_sdf,
    #                  level=0.0,
    #                  x_range=(-2, 2),
    #                  y_range=(-2, 2),
    #                  z_range=(-2, 2),
    #                  resolution=50)