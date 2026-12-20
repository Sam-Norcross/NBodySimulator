export main

using Plots
using DifferentialEquations
using LinearAlgebra



"""
Potential of the dark matter halo in the volume
Currently uses an NFW profile, centered on the origin

Units should match those detemined by G (recommended: rho0 in units of Msun / pc^3, rs in units of pc)
"""
function dm_potential(r, rhat, G; rho0=0.01, rs=15e3)

    # dm(r) = -4 * pi * G * rho0 * rs^3 / r * log(1 + r / rs)   # gravitational potential
    # pc^3 / (Msun Myr^2) * Msun / pc^3 * pc^3 / pc = 1 / Myr^2 * pc^2 = (pc / Myr)^2

    g = 4 * pi * G * rho0 * rs^3

    # r^-1 log(1 + (1 / rs) r)
    # (-r^-2 log(1 + (1 / rs) r) + r^-1 * (1 + (1 / rs) r)^-1 * (1/rs)) * rhat
    # (-1 / r^2 log(1 + (r / rs)) + 1 / (r * rs * (1 + (r / rs)))) * rhat
    # (-1 / r^2 log(1 + (r / rs)) + 1 / (r * rs + r^2)) * rhat

    g = -4 * pi * G * rho0 * rs^3 / r^2 * (log(1 + r / rs) - r / (rs + r)) * rhat

    return g

end



"""
Function to calculate ddu, used in solving the SecondOrderODEProblem defining the N-body problem

ddu/du/u are formatted as arrays with ndim elements, ex: [x1, y1, z1, x2, y2, z2, ...]
"""
function odefunc!(ddu, du, u, p, t) 
    # F = -G M m / r^2 = m a
    # a = -G M / r^2

    masses, N, ndims, G = p

    ddu .= 0.0    # TODO--necessary?

    # TODO--implement BCs--if a particle is a certain distance away, it could potentially be removed or ignored to save time

    # Iterate over each pair of masses, without double counting
    @inbounds @simd for n in 1:N
        
        # Calculate starting index and range for mass n
        n_ind = (n - 1) * ndims + 1
        n_range = n_ind:(n * ndims)

        for m in (n + 1):N

            # Calculate starting index and range for mass m
            m_ind = (m - 1) * ndims + 1
            m_range = m_ind:(m * ndims)



            # Calculate gravitational acceleration
            rVec = u[n_range] .- u[m_range] # Vector from m to n
            U = G * rVec / norm(rVec)^3

            ddu[n_range] += -U * masses[m]
            ddu[m_range] += U * masses[n]

        end

        # Add contributions from the dark matter halo (assumed to be centered on the origin)
        ddu[n_range] += masses[n] * dm_potential(norm(u[n_range]), u[n_range] ./ norm(u[n_range]), G)

    end

end



"""
Produces an animation of the solved SecondOrderODEProblem

sol is the entire solution object from the SecondOrderODEProblem
step determines the step size between frames
"""
function animate(N, ndims, sol; step=10, x_limit=(-1, 1), y_limit=(-1, 1), z_limit=(-1, 1))
    

    println("Beginning animate()")

    u_start = N * ndims + 1 # sol.u[t] is stored as [du, u], so u starts at this index
    frame_iter = 1:step:length(sol.t)
    nframes = length(frame_iter)

    U = Array(sol)[u_start:end, frame_iter]  # Format the solution as a matrix contaning the u vector (columns) at different timesteps


    # TODO--unfinished
    # # Calculate the max and min x, y, and z coordinates for displaying the graph
    # min_vals = zeros(ndims, nframes)
    # max_vals = zeros(ndims, nframes)

    # # Save the min value of each dimension in every frame
    # for j in 1:ndims
    #     min_vals[j, :] = minimum.(eachcol(U[ndims:ndims:end, :]))
    #     max_vals[j, :] = minimum.(eachcol(U[ndims:ndims:end, :]))
    # end



    anim = @animate for i in 1:nframes
        
        # Create a matrix where each row corresponds to x, y, or z coordinates and each column corresponds to a different mass
        u_reshaped = reshape(U[:, i], ndims, N)   # TODO--maybe combine with row below to reduce memory usage? 
        u_plot = collect.(eachrow(u_reshaped))  # Collect matrix into a vector of vectors to pass to plot
        
        # Set plot bounds
        plot(xlims=x_limit, ylims=y_limit, zlims=z_limit)  # TODO--is this the best solution?
        scatter!(u_plot...; label=false)

    end

    gif(anim, "NBody_Solution.gif") #; fps = )

end



"""
Returns a vector formatted as u = [x1, y1, z1, x2, y2, z2, ...] containing the initial positions to be passed to the SecondOrderODEProblem

Currently configured to return an exponential disk with a given aspect ratio, according to n = n0 (exp(-z / scale_thin) + 0.085 * exp(-z / scale_thick)) * exp(-R / scale_height)
"""
function initial_positions_3D(N; scale_height=8000, scale_thin=350, scale_thick=1000)  # Scale lengths and height in pc
    disk_ratio = 50 # Radius of the disk radius to height

    u = rand(N * 3) #.* u_scale

    @inbounds @simd for n in 1:N
        
        # Calculate starting index and range for mass n
        n_ind = (n - 1) * ndims + 1
        n_range = n_ind:(n * ndims)

        u[n_range]

        u[n_range[end]] ./= disk_ratio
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



"""
main() prepares, solves, and animates the solution to the N-body problem using the functions defined above
"""
function main() # TODO--make sure that arrays are all using the same data type
    G = 4.301e-3    # Gravitational constant, pc / Msun * (km/s)^2
    G *= (1 / 3.0857e13)^2 * (365.25 * 24 * 3600 * 10^6 / 1)^2   # * (pc / km)^2 * (s / Myr)^2
                    # Units of pc / Msun * km^2 / s^2 * (pc / km)^2 * (s / Myr)^2 = pc^3 / (Msun Myr^2)
                    # Using these units, a = -G M / r^2 has units of
                    # pc^3 / (Msun Myr^2) * Msun / pc^2 = pc / Myr^2
                    # TODO--ADD DOCSTRINGS  

    N = 200
    ndims = 3

    u0 = zeros(N * ndims)
    v0 = zeros(N * ndims)
    masses = zeros(N)

    # 2D tests

    # u0 = [1, 1, 0, 0, -1, -1, 1, 0]
    # v0 = [0, 0, 0, 0, 0, 0, 0, 0]
    # masses = [1.0, 1.0, 1.0, 1.0]

    # u0 = [1.0, 1.0, 0.0, 0.0]
    # v0 = [0.0, -2.0e-6, 0.0, 2.0e-6]
    # masses = [10000.0, 10000.0]




    # 3D tests
    # u0 = [1, 0, 0, 0, 1, 0]
    # v0 = [0, 0, 0, 0, 0, 0]
    # masses = [1, 1]

    # u0 = rand(N * ndims) .* 2 .- 1
    # v0 = rand(N * ndims) * 3e-6
    v0 = initial_velocities(N, ndims, u0)
    masses = rand(N * ndims)

    u0 = initial_positions_3D(N)
    v0 = initial_velocities(N, ndims, u0)
    masses = rand(N * ndims)



    tspan = (0.0, 5.0) # Myr
    dt = 0.01
    p = [masses, N, ndims, G]


    # # FOR TESTING ONLY--used for benchmarking odefunc!--TODO--performance could definitely be improved here
    # ddu0 = rand(N * ndims)
    # a = @time odefunc!(ddu0, v0, u0, p, 0)
    # println(a)


    odeProb = SecondOrderODEProblem(odefunc!, v0, u0, tspan, p)
    sol = solve(odeProb, Tsit5(); adaptive=false, dt=dt)  # TODO--implement this myself for fun?

    animate(N, ndims, sol; step=1, x_limit=(-1.5, 1.5), y_limit=(-1.5, 1.5), z_limit=(-1.5, 1.5))

end