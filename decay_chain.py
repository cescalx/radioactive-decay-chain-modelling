import numpy as np
import matplotlib.pyplot as plt


# constants
NA = 6.022e23  # Avogadro number (mol^-1)

# initial mass (g)
m0 = 1.0  

# molar mass (g/mol)
M = 234  

# initial number of atoms (N1(0))
N10 = (m0 / M) * NA

# half-lives (convert to seconds)
t_half_Th = 24.10 * 24 * 3600
t_half_Pa_m = 1.16 * 60

# decay constants
lambda_Th = np.log(2) / t_half_Th
lambda_Pa_m = np.log(2) / t_half_Pa_m

# time array (0 to 30 minutes)
t_max = 30 * 60
t = np.linspace(0, t_max, 1000)

# populations
N1 = N10 * np.exp(-lambda_Th * t)
N2 = (lambda_Th * N10 / (lambda_Pa_m - lambda_Th)) * (
    np.exp(-lambda_Th * t) - np.exp(-lambda_Pa_m * t)
)
# activity of Pa-234m
A2 = lambda_Pa_m * N2

# --- Plot N2 only (this is what you need for A2) ---
plt.figure(figsize=(10, 6))
plt.plot(t / 60, N2, color='#EA428B')

# find peak
peak_index = np.argmax(N2)
peak_time = t[peak_index] / 60
peak_value = N2[peak_index]

# mark peak
plt.axvline(peak_time, color='#243870', linestyle='--')
plt.scatter(peak_time, peak_value, color='#243870', zorder=5, marker= '$♡$', s=30)
plt.text(peak_time + 0.5, peak_value, f"Peak ≈ {peak_time:.1f} min")
# --- Adjustable label position ---
# label_x = 1.5   # move left/right (minutes)
# label_y = peak_value * 0.6   # move up/down
# plt.text(label_x, label_y, "Build-up region")
# Optional: always centered in shaded region
label_x = 2.5  # middle of shaded region (0 to 5 min)
label_y = peak_value * 0.1
plt.text(label_x, label_y, "Build-up region", ha='center', color="#C2005E")


# shade build-up region (first ~5 minutes)
plt.axvspan(0, 5, alpha=0.2, color='#E581B1')

plt.xlabel('Time (minutes)')
plt.ylabel(r'$N_{2}(t)$ (atoms)')
plt.title(r'Population of $^{234\mathrm{m}}_{91}\mathrm{Pa}$')
plt.grid()
plt.xlim(0, t_max / 60)
plt.show()

# --- Plot A2 (activity) ---
plt.figure(figsize=(10, 6))
plt.plot(t / 60, A2, color='#243870')

# find peak for A2
peak_index_A2 = np.argmax(A2)
peak_time_A2 = t[peak_index_A2] / 60
peak_value_A2 = A2[peak_index_A2]

# mark peak (same style as N2)
plt.axvline(peak_time_A2, color='#C2005E', linestyle='--')
plt.scatter(peak_time_A2, peak_value_A2, color='#C2005E', zorder=5, marker='$♡$', s=30)
plt.text(peak_time_A2 + 0.5, peak_value_A2, f"Peak ≈ {peak_time_A2:.1f} min")

# --- Adjustable label position ---
label_x_A2 = 2.5
label_y_A2 = peak_value_A2 * 0.1
plt.text(label_x_A2, label_y_A2, "Build-up region", ha='center', color="#243870")

# shade build-up region (first ~5 minutes)
plt.axvspan(0, 5, alpha=0.2, color='#9CDCF4')

plt.xlabel('Time (minutes)')
plt.ylabel(r'$A_{2}(t)$ (Bq)')
plt.title(r'Activity of $^{234\mathrm{m}}_{91}\mathrm{Pa}$')
plt.grid()
plt.xlim(0, t_max / 60)
plt.show()



# --- Plot N1 separately (optional reference) ---
plt.figure(figsize=(10, 6))
plt.plot(t / 60, N1, color='#CC9CDF')
plt.xlabel('Time (minutes)')
plt.ylabel(r'$N_{1}(t)$ (atoms)')
plt.title(r'Population of $^{234}_{90}\mathrm{Th}$')
plt.grid()
plt.xlim(0, t_max / 60)
plt.show()

def bateman(N10, lambdas, t):
    n_isotopes = len(lambdas)
    N = np.zeros((n_isotopes, len(t)))
    
    for n in range(n_isotopes):
        
        # product of lambdas (λ1 * λ2 * ... λ_{n-1})
        if n == 0:
            prefactor = 1
        else:
            prefactor = np.prod(lambdas[:n])
        
        for i in range(n + 1):
            
            # denominator product
            denom = 1
            for j in range(n + 1):
                if j != i:
                    denom *= (lambdas[j] - lambdas[i])
            
            # add contribution
            N[n] += np.exp(-lambdas[i] * t) / denom
        
        N[n] *= N10 * prefactor
    
    return N


# ---------------- A3: FULL DECAY CHAIN ----------------

# additional half-lives (seconds)
t_half_Pa = 6.70 * 3600
t_half_U = 2.45e5 * 365 * 24 * 3600
t_half_Th230 = 7.54e4 * 365 * 24 * 3600
t_half_Ra = 1600 * 365 * 24 * 3600
t_half_Rn = 3.82 * 24 * 3600

# decay constants
lambda_Pa = np.log(2) / t_half_Pa
lambda_U = np.log(2) / t_half_U
lambda_Th230 = np.log(2) / t_half_Th230
lambda_Ra = np.log(2) / t_half_Ra
lambda_Rn = np.log(2) / t_half_Rn

# all lambdas in order
lambdas = [
    lambda_Th,
    lambda_Pa_m,
    lambda_Pa,
    lambda_U,
    lambda_Th230,
    lambda_Ra,
    lambda_Rn
]

# time arrays
t_short = np.linspace(1, 30 * 24 * 3600, 1000)  # 30 days
t_long = np.linspace(0, 100 * 365 * 24 * 3600, 2000)  # 100 years

# compute populations
N_short = bateman(N10, lambdas, t_short)
N_long = bateman(N10, lambdas, t_long)

labels = [
    r"$^{234}_{90}\mathrm{Th}$",
    r"$^{234\mathrm{m}}_{91}\mathrm{Pa}$",
    r"$^{234}_{91}\mathrm{Pa}$",
    r"$^{234}_{92}\mathrm{U}$",
    r"$^{230}_{90}\mathrm{Th}$",
    r"$^{226}_{88}\mathrm{Ra}$",
    r"$^{222}_{86}\mathrm{Rn}$"
]

# -------- short time (log scale) --------
plt.figure(figsize=(10, 6))
plt.plot(t_short / (24 * 3600), N_short[0], color="#9156A9", label=labels[0], marker= '$★$', markevery=100)
plt.plot(t_short / (24 * 3600), N_short[1], color="#EA428B", label=labels[1], marker= '$☀︎$', markevery=100)
plt.plot(t_short / (24 * 3600), N_short[2], color="#E9D461", label=labels[2], marker= '$✿$', markevery=100)
plt.plot(t_short / (24 * 3600), N_short[3], color="#E880B0", label=labels[3], marker= '$♥$', markevery=100)
plt.yscale('log')
plt.xlabel("Time (days)")
plt.ylabel(r'$N_i(t)$ (log scale)')
plt.title("Short time evolution (log scale)")
plt.legend()
plt.grid()
plt.show()

# -------- short ah time  (normalised) --------
plt.figure(figsize=(10, 6))
# correct normalisation (each isotope scaled to its own max so curves are visible)
plt.plot(t_short / (24 * 3600), N_short[0] / np.max(N_short[0]), color="#9156A9", label=labels[0], marker= '$★$', markevery=110)
plt.plot(t_short / (24 * 3600), N_short[1] / np.max(N_short[1]), color="#EA428B", label=labels[1], marker= '$☀︎$', markevery=100)
plt.plot(t_short / (24 * 3600), N_short[2] / np.max(N_short[2]), color="#E9D461", label=labels[2], marker= '$✿$', markevery=100)
plt.plot(t_short / (24 * 3600), N_short[3] / np.max(N_short[3]), color="#E880B0", label=labels[3], marker= '$♥$', markevery=100)
plt.xlabel("Time (days)")
plt.ylabel(r'$N_i(t)/N_0$')
plt.title("Short time evolution (normalised)")
plt.legend()
plt.grid()
plt.show()

# -------- long ah time (log scale) --------
plt.figure(figsize=(10, 6))
t_years = t_long / (365 * 24 * 3600)
plt.plot(t_years, N_long[0] / N10, color="#9156A9", label=labels[0], marker= '$★$', markevery=200)
plt.plot(t_years, N_long[1] / N10, color="#EA428B", label=labels[1], marker= '$☀︎$', markevery=110)
plt.plot(t_years, N_long[2] / N10, color="#E9D461", label=labels[2], marker= '$✿$', markevery=170)
plt.plot(t_years, N_long[3] / N10, color="#E880B0", label=labels[3], marker= '$♥$', markevery=200)
plt.plot(t_years, N_long[4] / N10, color="#7DD0F1", label=labels[4], marker= '$☁︎$', markevery=200)
plt.plot(t_years, N_long[5] / N10, color="#46389B", label=labels[5], marker= '$✦$', markevery=200)
plt.plot(t_years, N_long[6] / N10, color="#02ACA4", label=labels[6], marker= '$☾$', markevery=200)
plt.yscale('log')
plt.xlabel("Time (years)")
plt.ylabel(r'$N_i(t)$ (log scale)')
plt.title("Long time evolution (log scale)")
plt.legend()
plt.grid()
plt.show()

# -------- long agh time (normalised) --------
plt.figure(figsize=(10, 6))
plt.plot(t_years, N_long[0] / np.max(N_long[0]), color="#9156A9", label=labels[0], marker='$★$', markevery=100)
plt.plot(t_years, N_long[1] / np.max(N_long[1]), color="#EA428B", label=labels[1], marker='$☀︎$', markevery=150)
plt.plot(t_years, N_long[2] / np.max(N_long[2]), color="#E9D461", label=labels[2], marker='$✿$', markevery=200)
plt.plot(t_years, N_long[3] / np.max(N_long[3]), color="#E880B0", label=labels[3], marker='$♥$', markevery=200)
plt.plot(t_years, N_long[4] / np.max(N_long[4]), color="#7DD0F1", label=labels[4], marker='$☁︎$', markevery=200)
plt.plot(t_years, N_long[5] / np.max(N_long[5]), color="#46389B", label=labels[5], marker='$✦$', markevery=110)
plt.plot(t_years, N_long[6] / np.max(N_long[6]), color="#02ACA4", label=labels[6], marker='$☾$', markevery=170)

plt.xlim(0, 100)
plt.xlabel("Time (years)")
plt.ylabel(r'Normalised population $N_i(t)/N_i^{\max}$')
plt.title("Long time evolution (normalised)")
plt.legend()
plt.grid()
plt.show()

# consistent colours (same as population plots)
colors = ["#9156A9", "#EA428B", "#E9D461", "#E880B0", "#7DD0F1", "#46389B", "#02ACA4"]
markers = ['$★$', '$☀︎$', '$✿$', '$♥$', '$☁︎$', '$✦$', '$☾$']

# compute activities for all isotopes
A_short = np.array([lambdas[i] * N_short[i] for i in range(len(lambdas))])
A_long = np.array([lambdas[i] * N_long[i] for i in range(len(lambdas))])

# -------- activity: short time (log scale) --------
plt.figure(figsize=(10, 6))
t_days = t_short / (24 * 3600)
plt.plot(t_days, A_short[0], color="#9156A9", label=labels[0], marker='$★$', markevery=100)
plt.plot(t_days, A_short[1], color="#EA428B", label=labels[1], marker='$☀︎$', markevery=110)
plt.plot(t_days, A_short[2], color="#E9D461", label=labels[2], marker='$✿$', markevery=150)
plt.plot(t_days, A_short[3], color="#E880B0", label=labels[3], marker='$♥$', markevery=100)
plt.yscale('log')
plt.xlabel("Time (days)")
plt.ylabel(r'$A_i(t)$ (Bq)')
plt.title("Activity – short time range")
plt.legend()
plt.grid()
plt.show()

# -------- activity: long time (log scale) --------
plt.figure(figsize=(10, 6))
t_years = t_long / (365 * 24 * 3600)
plt.plot(t_years, A_long[0], color="#9156A9", label=labels[0], marker='$★$', markevery=100)
plt.plot(t_years, A_long[1], color="#EA428B", label=labels[1], marker='$☀︎$', markevery=150)
plt.plot(t_years, A_long[2], color="#E9D461", label=labels[2], marker='$✿$', markevery=200)
plt.plot(t_years, A_long[3], color="#E880B0", label=labels[3], marker='$♥$', markevery=200)
plt.plot(t_years, A_long[4], color="#7DD0F1", label=labels[4], marker='$☁︎$', markevery=200)
plt.plot(t_years, A_long[5], color="#46389B", label=labels[5], marker='$✦$', markevery=110)
plt.plot(t_years, A_long[6], color="#02ACA4", label=labels[6], marker='$☾$', markevery=150)
plt.yscale('log')
plt.xlabel("Time (years)")
plt.ylabel(r'$A_i(t)$ (Bq)')
plt.title("Activity – long time range")
plt.legend()
plt.grid()
plt.show()