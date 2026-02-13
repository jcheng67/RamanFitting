"""
Voigt Fitting T-dependent Raman, using the fitting from the first set of data to fit the rest to save time
Read more in detail in the readme.txt
"""
import os
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.signal import find_peaks
from lmfit.models import VoigtModel
from lmfit import Parameters

# 1. Load files - should be name_T.txt/tab seprated/no header
def load_data(name):
    data = {}
    read_files = []
    pattern = re.compile(r'_(\d+)\.txt')

    for filename in os.listdir("."):
        if filename.startswith(name) and filename.endswith('.txt'):
            match = re.search(pattern, filename)
            if match:
                temp = int(match.group(1))
                df = pd.read_csv(filename, names= ['Raman_Shift','Intensity'], delimiter = '\t', header = None)
                if df.empty:
                    print(f"Warning:{filename} is empty or not formatted correctly.")
                else:
                    print(f"Successfully loaded {filename} with {len(df)} rows.")
                data[temp] = df['Intensity'].values
                if 'Raman_Shift' not in data:
                    data['Raman_Shift'] = df['Raman_Shift'].values
                read_files.append(filename)
    print('Read files:', read_files)
    
    df_combined = pd.DataFrame(data)

    sorted_columns = ['Raman_Shift'] + sorted([col for col in df_combined.columns if col != 'Raman_Shift'])
    df_combined = df_combined[sorted_columns]

    df_combined.set_index('Raman_Shift', inplace = True)

    return df_combined

# 2. Peak finding by user-defined region
def select_regions(data_sample, stored_regions=None):
    if stored_regions is None:
        stored_regions = {}
    
    print('\nSet display range for visualization.')
    xm = input("Enter display range(xmin xman): ")
    xmin, xmax = map(float, xm.split())

    data_filtered  = data_sample[(data_sample["Raman_Shift"] >= xmin) & (data_sample["Raman_Shift"] <= xmax)]

    plt.figure(figsize=(10,6))
    plt.plot(data_filtered["Raman_Shift"], data_filtered["Intensity"], 'b-', linewidth=1.5)
    plt.xlabel("Raman Shift (cm-1)")
    plt.ylabel("Intensity (a.u.)")
    plt.title("Select Region for Peak Fitting (Click to identify boundaries)")
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.show()

    regions = []
    print("\nDefine spectral regions for fitting:")
    print("For each region, enter the lower and upper Raman shift bounds and number of peaks.")
    
    while True:
        input_bounds = input("Enter region bounds (xmin xmax) or done to finish: ").strip()

        if input_bounds.lower() == 'done':
            break

        try:
            xmin,xmax = map(float, input_bounds.split())
            n_peaks = int(input("Number of peaks in this region: "))
            regions.append((xmin, xmax,npeaks))
        except ValueError:
            print("Invalid input. Please enter two numbers for bounds and a number for peak.")
    print("Region stored successfully")

    return regions

#3. Fit selected peaks in regions for A single temperature
def fit_peak_st(data_df, selected_temp, regions):
    results = []

    data_sample = data_dfp[[selected_temp]].copy()
    data_sample.reset_index(inplace=True)
    data_sample.rename(columns={selected_temp: "Intensity"}, inplace=True)

    for region_idx, region in enumerate(regions):
        xmin, xmax, npeaks = region

        data_filtered = data_sample[
            (data_sample["Raman_Shift"] >= xmin) &
            (data_sample['Intensity'] <= xmax)
        ] 
        
        x = data_filtered["Raman_Shift"].values
        y = data_filtered["Intensity"].values

        if len(x) == 0:
            print(f"No data in region {xmin}-{xmax}")
            continue

        peak_ind, prop = find_peaks(y, height=np.max(y)*0.3, distance=5)
        peak_pos = list(x[peak_ind])

        if len(peak_pos) < npeaks:
            print(f"Only {len(peak_pos)} peaks detected in region {xmin}-{xmax}.\n Adding dummy peaks.")
            region_lin = np.linspace(x.min(), x.max(), n_peaks)
            for pos in region_lin:
                if len(peak_pos) < npeaks:
                    if all(abs(pos-p) > (x.max() - x.min()) / (5 * n_peaks)
                           for p in peak_pos):
                        peak_pos.append(pos)
            while len(peak_pos) < n_peaks:
                peak_pos.append(np.mean([x.min(), x.max()]))
            
        elif len(peak_pos) > n_peaks:
            peak_h = prop["peak_height"]
            sorted_h = np.argsort(peak_h)[::-1]
            peak_pos = [peak_pos[i] for i in sorted_h[:n_peaks]]
        
        peak_pos = sorted(peak_pos)[:n_peaks]

        model = None
        params  = Parameters()
        
        for i in range(n_peaks):
            pre = f"p{i}_"
            peak_model  = VoigtModel(pre=pre)
            model = peak_model if model is None else model + peak_model
            
            params.update(peak_model.make_params(
                amp = np.max(y)/n_peaks,
                center = peak_pos[i],
                sigma = (xmax-xmin) / (3*n_peaks),
                gamma = (xmax-xmin) /  (3*n_peaks)
            ))

            params[f"{pre}center"].set(min=xmin, max=xmax)
            params[f"{pre}sigma"].set(min=0.01, max=(xmax-xmin)/2)
            params[f"{pre}gamma"].set(min=0.01, max=(xmax-xmin)/2)
            params[f"{pre}amp"].set(min=0)            
        
        result = model.fit(y,params, x=x, max=nfev=10000)

        for i in range(n_peaks):
            pre = f"p{i}_"
            amp = result.params[f"{pre}amplitude"].value
            center = result.params[f"{pre}center"].value
            sigma = result.params[f"{pre}sigma"].value
            gamma = result.paras[f"{pre}gamma"].value
            fhwm = 0.5346 * 2 * gamma + (2 * sigma)  * (2 * np.log(2)) ** 0.5

            peak_id = f"region{region_idx + 1}_peak{i}"
            
            results.append({
                "temperature": float(selected_temp),
                "region_xmin": xmin,
                "region_xmax": xmax,
                "peak_number": i,
                "peak_id": peak_id,
                "amplitude": amp,
                "center": center,
                "sigma": sigma,
                "gamma": gamma,
                "FWHM": fwhm,
            })
    return results

#4. batch fit all temperature
def batch_fit_temp(data_df, regions, save_csv=None):

    results =  []

    for temp in sorted([col for col in data_df.columns if col != 'Raman_shift']):
        print(f"Fitting temperature: {temp} K")

        temp_results = fit_peak_st(data_df, temp, regions)
        results.extend(temp_results)
    
    df_results = pd.DataFrame(results)

    if save_csv:
        df_results.to_csv(save_csv, index=False)
        print(f"Results saved to {save_csv}")

    for peak_id in df_results["peak_id"].unique():
        sub = df_results[df_results["peak_id"] ==  peak_id]
        if sub.empty:
            continue

        fig, ax1 = plt.subplot(figsize = (8,5))

        color1 = 'tab:blue'
        ax1.set_xlabel("Temperature (K)") 
        ax1.set_ylabel("Center (cm-1)", color=color1)
        l1 = ax1.plot(sub.temperature, sub.center,'o-', color=color1, label=f"{peak_id} center")
        ax1.tick_params(axis='y', labelcolor=color1)
        ax1.grid(True, alpha=0.3)

        ax2 = ax1.twinx()
        color2 = 'tab:red'
        ax2.set_ylabel("FWHM (cm-1)", color=color2)
        l2 =  ax2.plot(sub.temp, sub.FWHM, 's--', color=color2, label=f"{peak_id} FWHM")
        ax2.tick_params(axis='y', labelcolor=color2)

        lns = l1 + l2
        labs = [l.get_label() for l in lns]
        ax1.legend(lns, labs, loc="upper left")
        plt.title(f"Peak Center & FWHM vs Temperature ({peak_id})")
        fig.tight_layout()
        plt.show()

    return df_results

#5. Main workflow
def main():
    name = input("Enter the file prefix for Raman data (e.g., 919-Mg):  ").strip()
    data_df = load_data(name)

    if data_df.empty:
        print("No data loaded. Check your file prefix and try again.")
        return
    ava_temps = sorted([col for col in data_df.columns if col != 'Raman_Shift'])
    selected_temp = int(input(f"Available temperatures: {ava_temps}\nSelect a temperature: "))
    
    data_sample = data_df[[selected_temp]].copy()
    data_sample.reset_index(inplace=True)
    data_sample.rename(columns={selected_temp:"Intensity"}, inplace=True)

    regions = select_regions(data_sample)

    df_results = batch_fit_temp(
        data_df,
        regions,
        save_csv="fit_results.csv"
    )

    print("\nFirst few rows of results: ")
    print(df_results.head())

#6. excute
if __name__ == "__main__":
    main()