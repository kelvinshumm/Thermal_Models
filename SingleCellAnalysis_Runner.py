from SingleCellAnalysis import SingleCellAnalysis
import matplotlib.pyplot as plt

s = SingleCellAnalysis()

# Cell properties - UPDATE with your actual cell/test values
s.cellProperties(
    cell_diameter=0.0186,             # m
    cell_height=0.0652,               # m
    cell_mass=0.047,                # kg
    cell_internal_resistance=0.008,   # Ohm
    current=3.0,                    # A, fallback constant current - only used if test_data_grabber doesn't find a current column
    time=681.6,                     # s, fallback duration - only used if test_data_grabber hasn't loaded test data yet (once loaded, actual test duration is auto-detected)
    loc= (-2, -1, 0, 1, 2),                          # sensor location code(s): -2=bottom, -1=lower-mid, 0=middle, 1=upper-mid, 2=top; pass a list for multiple sensors
)

# Air properties - UPDATE with your test's air/cooling conditions
s.airProperties(
    air_density=1.1614,             # kg/m3, at ~25-27C (1.225 is the 15C sea-level value, not 25C)
    air_thermal_conductivity=0.02625,# W/mK, at ~25-27C
    air_specific_heat_capacity=1007,# J/kgC, at ~25-27C
    air_dynamic_viscosity=18.46e-6, # Pa*s, at ~25-27C
    ambient_temp=25,                # C, note: overwritten by test_data_grabber's first measured temperature once test data is loaded
    air_velocity=0,                 # m/s, 0 = natural convection only
)

# Mesh setup
s.solver_setter(number_nodes=50)

# Load test data - UPDATE PATH; .csv or .xlsx both work, and a Voltage/Current column (if present, in that order after Time/Temperature) will be used for accurate time-varying heat generation
s.test_data_grabber(r"C:\Users\kelvi\Downloads\LHR\Coding\Thermal_Models\07-23-single-cell-test-run-1.csv")

# Fit thermal conductivity (k) and specific heat capacity (c) to the measured data
k_initial_guess = 5      # W/mK
c_initial_guess = 1000   # J/kgC
k_fit, c_fit = s.thermal_prop_guess(k_initial_guess, c_initial_guess)

print(f"Best fit thermal conductivity: {k_fit:.4f} W/mK")
print(f"Best fit specific heat capacity: {c_fit:.4f} J/kgC")

# Run simulation with fitted values and compare against measured data
_, time_vals, t_sim = s.cell_simulation(k_fit, c_fit)

location = s.temp_sensor_loc
if not isinstance(location, (list, tuple)):
    location = [location]

plt.figure(figsize=(10, 6))
plt.plot(s.time_measured, s.temperature_measured, 'o', label="Measured (sensor 1)")
plt.plot(time_vals, t_sim[:, location[0]], '-', label="Simulated (sensor 1)")
plt.xlabel("Time (s)")
plt.ylabel("Temperature (C)")
plt.title("Single Cell Thermal Fit")
plt.legend()
plt.tight_layout()
plt.show()
