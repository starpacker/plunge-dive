import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

N_data = np.array([1, 2, 4, 8])

# Average times from the table (minutes)
# 1: Single scull, 2: Pair-oared, 4: Without cox, 8: Heavyweight
times_data = np.array([
    np.mean([7.16, 7.25, 7.28, 7.17]),
    np.mean([6.87, 6.92, 6.95, 6.77]),
    np.mean([6.33, 6.42, 6.48, 6.13]),
    np.mean([5.87, 5.92, 5.82, 5.73])
])

# --- 2. Theoretical Model ---
# We derived V ~ N^(1/9), so Time ~ N^(-1/9)
def theoretical_scaling(N, C):
    return C * N**(-1.0/9.0)

# Fit the theoretical curve to the actual data to find the best constant C
popt, pcov = curve_fit(theoretical_scaling, N_data, times_data)
C_optimal = popt[0]

# Generate smooth line for plotting the theory
N_smooth = np.linspace(1, 9, 100)
t_theory = theoretical_scaling(N_smooth, C_optimal)

plt.figure(figsize=(8, 6))

# Plot Actual Data
plt.plot(N_data, times_data, 'ro', markersize=8, label='Avg. Olympic Times')

# Plot Theoretical Curve
plt.plot(N_smooth, t_theory, 'b--', linewidth=2, label=r'Theory: $t \propto N^{-1/9}$')

plt.title('Olympic Rowing Performance: Data vs. Scaling Law', fontsize=14)
plt.xlabel('Number of Oarsmen ($N$)', fontsize=12)
plt.ylabel('Time for 2000m (minutes)', fontsize=12)
plt.grid(True, which='both', linestyle='--', alpha=0.7)
plt.legend(fontsize=12)

plt.xticks([1, 2, 3, 4, 5, 6, 7, 8])

plt.tight_layout()
plt.savefig('rowing_scaling.png')
# plt.show()


print(f"Optimal Constant C (Time for N=1): {C_optimal:.4f} min")