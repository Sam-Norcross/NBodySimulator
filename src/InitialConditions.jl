export initial_positions_3D, initial_velocities

"""
Returns vectors u, v, and m formatted as u = [x1, y1, z1, x2, y2, z2, ...] and v = [vx1, vy1, vz1, ...], and 
m = [m1, m2, m3, ...], which contain the initial positions, velocities and masses to be passed to the SecondOrderODEProblem

This function is set up to (broadly) mirror the observed structure of the Milky Way Galaxy

Positions are determined in an exponential thin/thick disk, according to

    n = n0 (exp(-z / scale_thin) + 0.085 * exp(-z / scale_thick)) * exp(-R / scale_height)

    --(24.9), Carroll and Ostlie, An Introduction to Modern Astrophysics (page 883).

Velocities are determined according to the freeman formula,

    v_r = 4pi G Sigma_0 y^2 (I_0(y) K_0(y) - I_1(y) K_1(y)),

where y = R / 2R_d, R_d = 2.5 kpc, Sigma_0 = M_disk / (2pi R_d^2), and M_disk = 6e10 M_sun (Galactic Dynamics, Binney and Tremaine, (2.615))

and # TODO--INCLUDE VELOCITY DISPERSION


"""
function initial_conditions_3D(N, G; scale_height=8000, scale_thin=350, scale_thick=1000)  # Scale lengths and height in pc
    
    u = zeros(N * 3)    # This method requires that ndims = 3
    v = zeros(N * 3)
    m = zeros(N)

    # Define distributions to draw random positions from
    thin_distr = Exponential(scale_thin)    # Thin disk
    thick_distr = Exponential(scale_thick)  # Thick disk
    disk_weights = [1, 0.085]   # Unnormalized weights for the disk distribution
    z_distr = MixtureModel([thin_distr, thick_distr], disk_weights / sum(disk_weights))

    R_distr = Exponential(scale_height) # Radial distribution

    

    # Sample positions from distributions
    R = rand(R_distr, N)
    phi = rand(N) * 2 * pi
    z = rand(z_distr, N)

    # Generate masses from a Chabrier IMF
    imf_chabrier = Chabrier2003(0.02, 200)
    m = rand(imf_chabrier, N)



    # Sort arrays by radius
    sort_ind = sortperm(R)

    R = R[sort_ind]
    phi = phi[sort_ind]
    z = z[sort_ind]

    m = m[sort_ind]



    # Convert from cylindrical to cartesian coordinates
    x = R .* cos.(phi)
    y = R .* sin.(phi)



    # Set up values for velocity calculation
    R_d = 2.5e3 # pc
    M_disk = 6.0e10 # M_sun
    Sig_0 = M_disk / (2 * pi * R_d^2)   # M_sun / pc^2
    y_vel = R ./ (2 * R_d)   # The Freeman equation typically uses "y", but this is already used above
    v_disk = @. sqrt(4 * pi * G * Sig_0 * R_d * y_vel^2 * (besseli(0, y_vel) * besselk(0, y_vel) - besseli(1, y_vel) * besselk(1, y_vel)))



    # enclosed_mass = 0    # enclosed_mass is a running sum of the mass at R < R[n]



    # Fill initial condition vectors
    @inbounds @simd for n in 1:N
        # Calculate starting index and range for mass n
        n_ind = 3 * (n - 1) + 1
        n_range = n_ind:(n * 3)

        u[n_ind] = x[n]
        u[n_ind + 1] = y[n]
        u[n_ind + 2] = z[n]


        
        # Add bulk rotation
        v[n_range[1:2]] .= [-sin(phi[n]), cos(phi[n])] * v_disk[n] / 2
        
        # v[n_range[1:2]] .= [-sin(phi[n]), cos(phi[n])] .* sqrt(G * enclosed_mass * 1.0e12 / R[n])
        # enclosed_mass = m[n]

        # v[n_range[1:2]] .= [-sin(phi[n]), cos(phi[n])] .* R[n] ./ 60  # Loose estimate

    end

    return u, v, m
end





"""
Returns a vector formatted as u = [x1, y1, z1, x2, y2, z2, ...] containing the initial positions to be passed to the SecondOrderODEProblem

Currently configured to return an exponential disk with a given aspect ratio, according to
n = n0 (exp(-z / scale_thin) + 0.085 * exp(-z / scale_thick)) * exp(-R / scale_height)
--(24.9), Carroll and Ostlie, An Introduction to Modern Astrophysics (page 883)


"""
function initial_positions_3D(N; scale_height=8000, scale_thin=350, scale_thick=1000)  # Scale lengths and height in pc
    
    # Define distributions to draw random positions from
    thin_distr = Exponential(scale_thin)    # Thin disk
    thick_distr = Exponential(scale_thick)  # Thick disk
    disk_weights = [1, 0.085]   # Unnormalized weights for the disk distribution
    z_distr = MixtureModel([thin_distr, thick_distr], disk_weights / sum(disk_weights))

    R_distr = Exponential(scale_height) # Radial distribution

    u = rand(N * 3)

    R = rand(R_distr, N)
    phi = rand(N) * 2 * pi
    z = rand(z_distr, N)

    x = R .* cos.(phi)
    y = R .* sin.(phi)


    @inbounds @simd for n in 1:N
        # Calculate starting index and range for mass n
        n_ind = 3 * (n - 1) + 1 # This function requires that ndims = 3
        # n_range = n_ind:(n * 3)

        u[n_ind] = x[n]
        u[n_ind + 1] = y[n]
        u[n_ind + 2] = z[n]

    end

    

    return u
end



"""
Accepts a u vector formatted as u = [x1, y1, z1, x2, y2, z2, ...] and returns a corresponding velocity vector

Accounts for bulk rotation and average velocity dispersion
"""
function initial_velocities(N, ndims, u; v_scale=1)  # TODO--add average velocity dispersion

    v0_vector = zeros(N * ndims)
    
    @inbounds @simd for n in 1:N
        # Calculate the range in u containing the coordinates of each mass
        n_ind = (n - 1) * ndims + 1
        n_range = n_ind:(n * ndims)

        # Add bulk rotation
        theta = atan(u[n_range[2]], u[n_range[1]])
        v0_vector[n_range[1:2]] .= v_scale .* [-sin(theta), cos(theta)]

        # Add average velocity dispersion

    end

    return v0_vector
end