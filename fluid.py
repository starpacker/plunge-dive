import numpy as np
import matplotlib.pyplot as plt

def analytical_solution(z, t, U, omega, nu):
    """
    Calculates the steady-state analytical solution for Stokes' 2nd problem.
    u(z,t) = U * exp(-z * k) * cos(omega * t - z * k)
    where k = sqrt(omega / (2 * nu))
    """
    k = np.sqrt(omega / (2.0 * nu))
    return U * np.exp(-k * z) * np.cos(omega * t - k * z)

def main():
    # ---------------------------------------------------------
    # 1. Parameter Setup
    # ---------------------------------------------------------
    nu = 0.01          
    omega = 2.0        
    U = 1.0           
    period = 2 * np.pi / omega
    
    # Domain Parameters
    # We choose z_max sufficiently large so the "free surface" BC 
    # doesn't interfere with the boundary layer.
    z_max = 1.0        
    dz = 0.01        
    
    # Time Stepping Parameters
    # Stability condition for diffusion: sigma = nu * dt / dz^2 <= 0.5
    # Let's set sigma = 0.4 for stability
    sigma = 0.4
    dt = sigma * (dz**2) / nu
    
    z = np.arange(0, z_max + dz, dz)
    nz = len(z)
    
    # ---------------------------------------------------------
    # 2. Initialization
    # ---------------------------------------------------------
    # Initial condition: Fluid is at rest
    u = np.zeros(nz)      
    u_new = np.zeros(nz)  

    t = 0.0
    
    num_warmup_periods = 3
    total_sim_time = (num_warmup_periods + 1) * period
    
    # We will plot at phases: 0, pi/2, pi, 3pi/2 of the last cycle
    plot_start_time = num_warmup_periods * period
    snapshots_target_times = [
        plot_start_time,
        plot_start_time + 0.25 * period,
        plot_start_time + 0.50 * period,
        plot_start_time + 0.75 * period
    ]
    
    # Storage for plotting
    snapshot_data = [] 
    
    snapshot_idx = 0
    
    # ---------------------------------------------------------
    # 3. Time Stepping Loop
    # ---------------------------------------------------------
    while t < total_sim_time:
        
        if snapshot_idx < len(snapshots_target_times):
            if t >= snapshots_target_times[snapshot_idx]:
                u_ana = analytical_solution(z, t, U, omega, nu)
                snapshot_data.append((t, u.copy(), u_ana))
                snapshot_idx += 1

        # 1. Interior nodes (Central Difference for space, Forward for time)
        # u_new[j] = u[j] + sigma * (u[j+1] - 2*u[j] + u[j-1])
        # Using vectorization for speed:
        u_new[1:-1] = u[1:-1] + sigma * (u[2:] - 2*u[1:-1] + u[:-2])
        
        t += dt
        
        # 2. Boundary Conditions
        
        # Bottom BC (z=0): Oscillating wall
        u_new[0] = U * np.cos(omega * t)
        
        # Top BC (z=z_max): Free surface (du/dz = 0)
        # Numerical approximation: u[N] = u[N-1]
        u_new[-1] = u_new[-2]
        
        # Update array for next iteration
        u[:] = u_new[:]

    # ---------------------------------------------------------
    # 4. Plotting
    # ---------------------------------------------------------
    fig, axes = plt.subplots(2, 2, figsize=(10, 8), sharex=True, sharey=True)
    axes = axes.flatten()
    
    phases = ["0", "T/4", "T/2", "3T/4"]
    
    for i, ax in enumerate(axes):
        if i >= len(snapshot_data): break
        
        time_val, u_num, u_ana = snapshot_data[i]
        
        ax.plot(u_num, z, 'o', fillstyle='none', label='Numerical (FD)', markersize=4, color='blue')
        
        ax.plot(u_ana, z, '-', label='Analytical', color='red', linewidth=1.5)
        
        ax.set_title(f"Phase: {phases[i]} (t = {time_val:.2f}s)")
        ax.set_ylabel("Height z (m)")
        ax.grid(True, alpha=0.3)
        if i == 0:
            ax.legend()
            
    for ax in axes[-2:]:
        ax.set_xlabel("Velocity u (m/s)")

    param_str = (f"Parameters: $\\nu={nu}$, $\\omega={omega}$, $U={U}$, "
                 f"$\\Delta z={dz}$, $\\Delta t={dt:.5f}$")
    fig.suptitle(f"Stokes' Second Problem: Numerical vs Analytical\n{param_str}", fontsize=14)
    
    plt.tight_layout()
    plt.subplots_adjust(top=0.88) 
    
    # Save output
    plt.savefig('stokes_flow_solution.pdf')
    print("Figure saved as stokes_flow_solution.pdf")
    plt.show()

if __name__ == "__main__":
    main()