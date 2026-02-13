# RamanFitting
Temperature dependent Raman Voigt fit with ability to fine tune regions/peaks.

================================================================================
                    RAMAN SPECTROSCOPY VOIGT FITTING SCRIPT
                              README.txt
================================================================================

OVERVIEW
--------
This Python script performs automated Voigt profile fitting on temperature-
dependent Raman spectroscopy data. The workflow involves:
1. Loading multiple Raman spectra at different temperatures
2. Interactively selecting spectral regions containing peaks
3. Fitting Voigt profiles to identified peaks in a reference spectrum
4. Applying the same fitting approach to all temperature datasets
5. Tracking peak position (center) and linewidth (FWHM) vs temperature

The Voigt profile is a convolution of Gaussian and Lorentzian lineshapes,
commonly used for Raman spectroscopy where both inhomogeneous (Gaussian) and
homogeneous (Lorentzian) broadening mechanisms are present.


REQUIREMENTS
------------
Python 3.x with the following packages:
- numpy
- pandas
- matplotlib
- scipy
- lmfit



INPUT FILE FORMAT
-----------------
Files must follow this naming convention:
    <prefix>_<temperature>.txt

Example:
    919-Mg_300.txt   (spectrum at 300 K)
    919-Mg_400.txt   (spectrum at 400 K)
    919-Mg_500.txt   (spectrum at 500 K)

File format requirements:
- Tab-separated values (.txt extension)
- Two columns: Raman_Shift (cm⁻¹) and Intensity (arbitrary units)
- NO header row
- Place all files in the same directory as the script

Example file content:
    100.5   1234.5
    100.6   1245.8
    100.7   1256.2
    ...


================================================================================
                        FUNCTION DESCRIPTIONS
================================================================================

1. load_data(name)
------------------
PURPOSE:
    Loads all Raman spectrum files matching the specified prefix and organizes
    them into a single pandas DataFrame with temperatures as columns.

PARAMETERS:
    name (str): File prefix (e.g., "919-Mg")

PROCESS:
    1. Scans current directory for files matching pattern: name_XXX.txt
    2. Extracts temperature from filename using regex pattern '_(\d+)\.txt'
    3. Reads each file as tab-separated data with columns [Raman_Shift, Intensity]
    4. Combines all spectra into a single DataFrame
    5. Sorts columns by temperature (ascending)
    6. Sets Raman_Shift as the index

RETURNS:
    pd.DataFrame: Multi-column DataFrame where:
        - Index: Raman_Shift values (cm⁻¹)
        - Columns: Temperature values (K)
        - Values: Intensity at each (shift, temperature) point

EXAMPLE USAGE:
    data_df = load_data("919-Mg")
    # Loads: 919-Mg_300.txt, 919-Mg_400.txt, etc.

OUTPUT MESSAGES:
    - Success: "Successfully loaded <filename> with <N> rows."
    - Warning: "Warning: <filename> is empty or not formatted correctly."
    - Summary: "Read files: [list of loaded files]"


2. select_regions(data_sample, stored_regions=None)
---------------------------------------------------
PURPOSE:
    Interactive function to visualize the spectrum and define spectral regions
    containing peaks to be fitted. This allows users to focus fitting efforts
    on specific parts of the spectrum.

PARAMETERS:
    data_sample (pd.DataFrame): Single-temperature spectrum with columns
                                ['Raman_Shift', 'Intensity']
    stored_regions (dict): Optional pre-defined regions (currently unused)

PROCESS:
    1. Prompts user for display range (xmin xmax) for initial visualization
    2. Plots the spectrum in the specified range
    3. User interactively defines regions by entering:
       - Region bounds: xmin xmax (Raman shift range in cm⁻¹)
       - Number of peaks in that region
    4. Repeats until user types "done"

RETURNS:
    list of tuples: Each tuple is (xmin, xmax, npeaks) defining a fitting region

EXAMPLE USAGE:
    regions = select_regions(data_sample)
    
    User interaction:
    > Enter display range(xmin xmax): 100 600
    [Plot appears]
    > Enter region bounds (xmin xmax) or done to finish: 150 250
    > Number of peaks in this region: 2
    > Enter region bounds (xmin xmax) or done to finish: 400 500
    > Number of peaks in this region: 1
    > Enter region bounds (xmin xmax) or done to finish: done

TYPICAL WORKFLOW:
    - Visually identify clusters of peaks in the plotted spectrum
    - Define tight regions around each cluster
    - Specify the expected number of peaks in each region
    - Multiple regions allow fitting of separated peak groups independently


3. fit_peak_st(data_df, selected_temp, regions)
-----------------------------------------------
PURPOSE:
    Fits Voigt profiles to peaks in a SINGLE temperature spectrum across all
    defined regions. This function performs the core spectral deconvolution.

PARAMETERS:
    data_df (pd.DataFrame): Complete dataset (all temperatures)
    selected_temp (int/float): Temperature to fit (column name in data_df)
    regions (list): List of (xmin, xmax, npeaks) tuples from select_regions()

PROCESS:
    For each region:
    1. Extracts data within the region bounds
    2. Uses scipy.signal.find_peaks() to locate peak positions automatically:
       - Height threshold: 30% of maximum intensity
       - Minimum separation: 5 data points
    3. Adjusts peak count if needed:
       - Too few peaks detected: adds dummy peaks at regular intervals
       - Too many peaks detected: keeps only the highest peaks
    4. Creates composite Voigt model:
       - One VoigtModel per peak with prefix "p0_", "p1_", etc.
       - Models are summed: total_model = p0_voigt + p1_voigt + ...
    5. Sets initial parameter guesses:
       - amplitude: max(y) / npeaks
       - center: detected peak position
       - sigma: (region_width) / (3 * npeaks)  [Gaussian component]
       - gamma: (region_width) / (3 * npeaks)  [Lorentzian component]
    6. Sets parameter bounds:
       - center: confined to region [xmin, xmax]
       - sigma, gamma: [0.01, region_width/2]
       - amplitude: must be positive
    7. Performs least-squares fit using lmfit
    8. Calculates FWHM from fitted parameters
    9. Stores results with unique peak identifiers

RETURNS:
    list of dict: Each dict contains fitted parameters for one peak:
        - temperature: Temperature of this spectrum
        - region_xmin, region_xmax: Region boundaries
        - peak_number: Peak index within region (0, 1, 2, ...)
        - peak_id: Unique identifier (e.g., "region1_peak0")
        - amplitude: Voigt amplitude parameter
        - center: Peak center position (cm⁻¹)
        - sigma: Gaussian width parameter
        - gamma: Lorentzian width parameter
        - FWHM: Full width at half maximum (cm⁻¹)

EXAMPLE USAGE:
    results = fit_peak_st(data_df, 300, regions)
    # Fits all peaks in all regions for the 300K spectrum

VOIGT PROFILE NOTES:
    The Voigt profile V(x) is the convolution of:
    - Gaussian: G(x) ∝ exp(-(x-x₀)²/(2σ²))
    - Lorentzian: L(x) ∝ γ/((x-x₀)² + γ²)
    
    Parameters:
    - center (x₀): Peak position
    - sigma (σ): Gaussian component width
    - gamma (γ): Lorentzian component width
    - amplitude: Overall intensity scaling
    
    FWHM calculation approximation:
    FWHM ≈ 0.5346 * 2 * gamma + sqrt(2*sigma² * 2*ln(2))


4. batch_fit_temp(data_df, regions, save_csv=None)
--------------------------------------------------
PURPOSE:
    Applies the fitting procedure to ALL temperatures in the dataset. Uses the
    same region definitions and fitting strategy for each temperature, enabling
    systematic tracking of peak evolution with temperature.

PARAMETERS:
    data_df (pd.DataFrame): Complete dataset with all temperatures
    regions (list): Region definitions from select_regions()
    save_csv (str, optional): Filename to save results CSV

PROCESS:
    1. Iterates through all temperature columns in data_df (sorted order)
    2. For each temperature:
       - Calls fit_peak_st() to fit all peaks in all regions
       - Prints progress message
       - Accumulates results
    3. Converts all results to a pandas DataFrame
    4. Optionally saves to CSV file
    5. Generates visualization plots for each unique peak:
       - Dual-axis plot showing:
         * Left axis (blue): Peak center vs temperature
         * Right axis (red): FWHM vs temperature
       - One plot per peak_id
    6. Displays plots interactively

RETURNS:
    pd.DataFrame: Combined results for all temperatures and peaks

EXAMPLE USAGE:
    df_results = batch_fit_temp(data_df, regions, save_csv="fit_results.csv")

OUTPUT CSV STRUCTURE:
    Columns: temperature, region_xmin, region_xmax, peak_number, peak_id,
             amplitude, center, sigma, gamma, FWHM
    
    Each row represents one fitted peak at one temperature.

VISUALIZATION:
    For each peak, the plots show:
    - Center shift: Indicates structural changes, phase transitions, or
                    thermal expansion effects
    - FWHM broadening: Indicates phonon lifetime changes, disorder, or
                       anharmonic effects
    
    Typical observations:
    - Peak softening: Center decreases with temperature (red-shift)
    - Linewidth increase: FWHM increases due to phonon-phonon scattering


5. main()
---------
PURPOSE:
    Top-level orchestration function that implements the complete workflow.
    This is the primary entry point when running the script.

PROCESS:
    1. Prompts user for file prefix
    2. Loads all matching data files using load_data()
    3. Displays available temperatures
    4. Asks user to select a reference temperature for region definition
    5. Prepares single-temperature sample for visualization
    6. Calls select_regions() for interactive region selection
    7. Calls batch_fit_temp() to fit all temperatures
    8. Saves results to "fit_results.csv"
    9. Displays first few rows of results

PARAMETERS:
    None (interactive user input)

RETURNS:
    None (side effects: creates CSV, displays plots)

EXAMPLE USAGE:
    python RamanFit.py
    
    User interaction:
    > Enter the file prefix for Raman data (e.g., 919-Mg): 919-Mg
    [Files loaded]
    > Available temperatures: [300, 400, 500, 600]
    > Select a temperature: 300
    [Region selection interface]
    ...
    [Fitting proceeds for all temperatures]


================================================================================
                            USAGE INSTRUCTIONS
================================================================================

COMPLETE WORKFLOW
-----------------

1. PREPARE YOUR DATA
   - Name files as: prefix_temperature.txt
   - Ensure tab-separated format with no headers
   - Place all files in the script directory

2. RUN THE SCRIPT
   $ python RamanFit.py

3. ENTER FILE PREFIX
   > Enter the file prefix for Raman data (e.g., 919-Mg): MyData

4. SELECT REFERENCE TEMPERATURE
   The script will display available temperatures from your files.
   Choose one representative temperature for defining fitting regions.
   > Select a temperature: 300

5. DEFINE DISPLAY RANGE
   > Enter display range(xmin xmax): 100 800
   
   A plot will appear showing your spectrum. Use this to identify regions
   containing peaks.

6. DEFINE FITTING REGIONS
   For each cluster of peaks:
   > Enter region bounds (xmin xmax) or done to finish: 200 350
   > Number of peaks in this region: 2
   
   Repeat for all regions, then type "done":
   > Enter region bounds (xmin xmax) or done to finish: done

7. AUTOMATIC FITTING
   The script will now:
   - Fit all peaks in all regions for all temperatures
   - Display progress for each temperature
   - Generate plots showing temperature dependence
   - Save results to fit_results.csv

8. ANALYZE RESULTS
   - Check fit_results.csv for numerical data
   - Review plots for each peak's temperature evolution
   - Look for anomalies, phase transitions, or systematic trends


ADVANCED USAGE: CALLING FUNCTIONS DIRECTLY
-------------------------------------------

If you want to use functions independently in your own script:

```python
import pandas as pd
from RamanFit import load_data, select_regions, fit_peak_st, batch_fit_temp

# Load data
data = load_data("919-Mg")

# Prepare a reference spectrum
reference_temp = 300
data_sample = data[[reference_temp]].copy()
data_sample.reset_index(inplace=True)
data_sample.rename(columns={reference_temp: "Intensity"}, inplace=True)

# Define regions interactively
regions = select_regions(data_sample)

# Or define regions programmatically (skip interactive selection)
regions = [
    (150, 250, 2),  # Region 1: 150-250 cm⁻¹, 2 peaks
    (400, 500, 1),  # Region 2: 400-500 cm⁻¹, 1 peak
]

# Fit a single temperature
results_300K = fit_peak_st(data, 300, regions)

# Fit all temperatures
all_results = batch_fit_temp(data, regions, save_csv="my_results.csv")

# Access specific peak data
peak1_data = all_results[all_results['peak_id'] == 'region1_peak0']
print(peak1_data[['temperature', 'center', 'FWHM']])
```


================================================================================
                            OUTPUT DESCRIPTION
================================================================================

CSV OUTPUT (fit_results.csv)
----------------------------
Columns:
- temperature (K): Temperature of the spectrum
- region_xmin (cm⁻¹): Lower bound of fitting region
- region_xmax (cm⁻¹): Upper bound of fitting region
- peak_number: Peak index within region (0-indexed)
- peak_id: Unique identifier (e.g., "region1_peak0")
- amplitude: Voigt profile amplitude
- center (cm⁻¹): Peak center position (Raman shift)
- sigma (cm⁻¹): Gaussian component width
- gamma (cm⁻¹): Lorentzian component width
- FWHM (cm⁻¹): Full width at half maximum

PLOT OUTPUT
-----------
One plot per peak showing:
- X-axis: Temperature (K)
- Left Y-axis (blue, circles): Peak center position
- Right Y-axis (red, squares): FWHM
- Grid for easy reading
- Legend identifying each peak


================================================================================
                            TROUBLESHOOTING
================================================================================

PROBLEM: "No data loaded. Check your file prefix and try again."
SOLUTION: 
- Verify files are in the same directory as the script
- Check filename format: prefix_temperature.txt
- Ensure files have .txt extension
- Check that files contain tab-separated data

PROBLEM: "Warning: filename is empty or not formatted correctly."
SOLUTION:
- Open file in text editor
- Ensure tab-separated (not space-separated)
- Remove any header rows
- Check for empty lines or special characters

PROBLEM: "Only X peaks detected in region..."
SOLUTION:
- Adjust region bounds to better isolate peaks
- Check if peak height threshold (30% of max) is appropriate
- Verify expected number of peaks matches reality
- Script will add dummy peaks if needed

PROBLEM: Fitting fails or produces unrealistic results
SOLUTION:
- Narrow region bounds to isolate peaks better
- Ensure regions don't overlap
- Check if initial guesses are reasonable
- Increase max_nfev parameter if fitting doesn't converge
- Verify data quality (noise, baseline, artifacts)

PROBLEM: Plots don't appear
SOLUTION:
- Ensure matplotlib backend is configured correctly
- Try adding plt.ion() at start of script for interactive mode
- Check if running in an environment that supports GUI


================================================================================
                        THEORETICAL BACKGROUND
================================================================================

RAMAN SPECTROSCOPY
------------------
Raman spectroscopy probes vibrational modes of molecules and crystals by
measuring inelastic scattering of monochromatic light. The Raman shift
corresponds to phonon energies in the material.

TEMPERATURE DEPENDENCE
----------------------
Peak parameters change with temperature due to:

1. CENTER SHIFT (Softening):
   - Thermal expansion increases bond lengths
   - Anharmonic potential causes frequency decrease
   - Phase transitions cause abrupt shifts

2. LINEWIDTH BROADENING (FWHM):
   - Increased phonon-phonon scattering at higher T
   - Reduced phonon lifetime
   - Typical T-dependence: FWHM ∝ (1 + n(T))
     where n(T) is the Bose-Einstein occupation number

VOIGT PROFILE
--------------
The Voigt profile combines:
- Gaussian: Inhomogeneous broadening (temperature, strain distribution)
- Lorentzian: Homogeneous broadening (lifetime effects, natural linewidth)

Real spectra often require Voigt fitting because both mechanisms are present.

================================================================================
                            VERSION HISTORY
================================================================================

Version 1.0 (Current)
- Initial release
- Voigt profile fitting with automatic peak detection
- Interactive region selection
- Batch processing of temperature series
- Automated visualization of temperature trends


================================================================================
                            CONTACT
================================================================================

For questions, bug reports, or feature requests, please contact the script
maintainer or refer to the project repository.


