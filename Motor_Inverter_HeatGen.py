import pandas as pd
import numpy as np
from scipy.interpolate import RegularGridInterpolator
import matplotlib.pyplot as plt

# efficiency table setup
eff_table = pd.read_csv('inverter_efficiency.csv', index_col=0)
torque_vals = eff_table.index.values.astype(float)
rpm_vals = eff_table.columns.astype(float)
efficiency_interp = RegularGridInterpolator((torque_vals, rpm_vals), eff_table.values, bounds_error=False, fill_value=0)

def calc_inverter_efficiency(torque, rpm):
    return efficiency_interp([[torque, rpm]]).item()

eff_table2 = pd.read_csv('motor_efficiency.csv', index_col=0)
torque_vals2 = eff_table2.index.values.astype(float)
rpm_vals2 = eff_table2.columns.values.astype(float)
efficiency_interp2 = RegularGridInterpolator((torque_vals2, rpm_vals2), eff_table2.values, bounds_error=False, fill_value=0)

def calc_motor_efficiency(torque, rpm):
    return efficiency_interp2([[torque, rpm]]).item()

# max power interval finder
def find_max_power_interval_optimized(file_path, output_file=None, sheet_name=0,
                                      time_col='Time', voltage_col='Voltage Input into DC', current_col='Current Input into DC', interval=30):
    df = pd.read_excel(file_path, sheet_name=sheet_name)

    # convert time column to seconds if needed
    if pd.api.types.is_datetime64_any_dtype(df[time_col]):
        df[time_col] = (df[time_col] - df[time_col].iloc[0]).dt.total_seconds()
    else:
        df[time_col] = pd.to_numeric(df[time_col], errors='coerce')

    df = df.dropna(subset=[time_col, voltage_col, current_col])
    df = df.dropna(subset=[time_col, voltage_col, current_col])
    for col in [voltage_col, current_col]:
        df = df[np.isfinite(df[col])]
        df = df[df[col].notnull()]
        df[col] = df[col].clip(lower=0, upper=1e6)

    # calculate Power
    time = df[time_col].to_numpy()
    power = (df[voltage_col].to_numpy() * df[current_col].to_numpy())
    df['Power'] = power

    left = 0
    window_sum = 0.0
    window_count = 0
    max_avg_power = -np.inf
    best_left = 0
    best_right = 0

    for right in range(len(time)):
        window_sum += power[right]
        window_count += 1

        while time[right] - time[left] > interval:
            window_sum -= power[left]
            window_count -= 1
            left += 1

        if time[right] - time[left] >= interval * 0.99:
            avg_power = window_sum / window_count
            if avg_power > max_avg_power:
                max_avg_power = avg_power
                best_left = left
                best_right = right

    start_time = time[best_left]
    end_time = time[best_right]
    df['MaxPowerInterval'] = ((df[time_col] >= start_time) & (df[time_col] <= end_time)).astype(int)

    # only keep rows in the max power interval
    df_interval = df[df['MaxPowerInterval'] == 1].copy()

    if output_file:
        df_interval.to_excel(output_file, index=False)
        print(f"Output saved to {output_file} with only the max power interval rows.")

    print(f"Interval with highest average power: {start_time:.2f}s to {end_time:.2f}s")
    print(f"Max average power: {max_avg_power:.2f} W")

    return df_interval

# save analysis
if __name__ == "__main__":
    # find max power interval and save to file - UPDATE PATH
    input_file = r"C:\Users\layla\Downloads\Log__2025_04_28__00_57_22.xlsx"
    output_file = r"C:\Users\kelvi\Downloads\LHR\Coding\maxPowerInterval.xlsx"
    df_interval = find_max_power_interval_optimized(input_file, output_file)

    # calculate efficiencies and losses for the interval
    df_interval["Inverter Efficiency"] = df_interval.apply(
        lambda row: calc_inverter_efficiency(row['Actual Torque'], row['RPM']), axis=1)
    df_interval['Inverter Losses'] = (100 - df_interval["Inverter Efficiency"]) / 100 * df_interval["Power"]
    df_interval["Power after Inverter"] = df_interval["Power"] * df_interval["Inverter Efficiency"] / 100
    df_interval["Motor Efficiency"] = df_interval.apply(
        lambda row: calc_motor_efficiency(row['Actual Torque'], row['RPM']), axis=1)
    df_interval['Motor Losses'] = (100 - df_interval["Motor Efficiency"]) / 100 * df_interval["Power after Inverter"]
    df_interval["Power after Motor"] = df_interval["Power after Inverter"] * df_interval["Motor Efficiency"] / 100
    df_interval['Total Heat Generation'] = df_interval['Inverter Losses'] + df_interval['Motor Losses']

    # save final results - UPDATE w/ PATH
    df_interval.to_excel(r"C:\Users\kelvi\Downloads\LHR\Coding\output_with_efficiency.xlsx", index=False) #change path if necessary
    print("Process Completed. Results saved to output_with_efficiency.xlsx")

    plt.figure(figsize=(10,6))
    plt.plot(df_interval["Time"], df_interval["Inverter Losses"], label="Inverter Losses")
    plt.plot(df_interval["Time"], df_interval["Motor Losses"], label="Motor Losses")
    plt.xlabel("Time (s)")
    plt.ylabel("Losses (W)")
    plt.title("Motor and Inverter Losses vs Time")
    plt.legend()
    plt.tight_layout()
    # plt.savefig(r"C:\Users\layla\Downloads\heat gen shit\losses_vs_time.png")  # <-- remove or comment out this line (if you don't want to save graph)
    plt.show()