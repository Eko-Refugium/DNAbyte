import os
import sys
import matplotlib.pyplot as plt
from datetime import datetime
import numpy as np

# Ensure the repo root is in the path
repo_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if repo_root not in sys.path:
    sys.path.insert(0, repo_root)

from dnabyte.params import Params
from simulations.simulation import Simulation


# define parameters of the simulation
repeats = 30

# Generate logarithmic years with adaptive clustering
# More points in the early years and around critical transitions
base_years = np.logspace(1, 5, 15)  # 10 to 100,000 years
# Add extra points for detailed transition analysis
transition_years = np.array([5000, 7500, 10000, 15000, 20000])
all_years_set = sorted(set(np.concatenate([base_years, transition_years]).astype(int)))
years = [int(y) for y in all_years_set for _ in range(repeats)]

# storage methods to test (excluding random as requested)
storage_methods = ['biogene', 'newstorage', 'permafrost', 'roomtemperature']

# collect results for all storage methods
all_results = {}

for storage_method in storage_methods:
    print(f"\n{'='*60}")
    print(f"Running simulation for storage method: {storage_method}")
    print(f"{'='*60}")
    
    # Adjust repeats for biogene to get more samples at longer times
    current_repeats = repeats * 2 if storage_method == 'biogene' else repeats
    
    # Extend year range for biogene to test longer degradation
    if storage_method == 'biogene':
        extended_years = np.logspace(1, 6, 20)  # 10 to 1,000,000 years for biogene
        transition_years = np.array([50000, 75000, 100000, 150000, 200000])
        extended_years_set = sorted(set(np.concatenate([extended_years, transition_years]).astype(int)))
        years_to_use = [int(y) for y in extended_years_set for _ in range(current_repeats)]
    else:
        years_to_use = years
    
    # set other parameters - using simpler, more stable parameters
    params = Params.params_range(
        name=f'storage_robustness_{storage_method}',
        filename='textfile_40b.txt',

        # encoding parameters
        encoding_method='wukong',
        binarization_method='default',
        sequence_length=200,
        max_homopolymer=4,
        min_gc=0.4,
        max_gc=0.6,
        
        # error channels
        storage_conditions=storage_method,
        years=years_to_use,
        
        # recovery
        recovery_method='debruijn',
        # kemer_size_debruijn=60,
        # min_coverage=5,
        # branch_ratio=0.2,
        mean=500,
        synthesis_method='nosynthpoly',
        
        # clustering
        clustering_method='mmseq',
    )

    # run simulation
    sim = Simulation(params)
    res = sim.run(paralel=False)

    # Debug: Check the structure of res
    if len(res) > 0:
        first_key = list(res.keys())[0]
        print(f"Sample key: {first_key}")
        print(f"Sample value status: {res[first_key].get('status')}")
        print(f"Total results: {len(res)}")

    # extract the success and failure counts for every year
    if storage_method == 'biogene':
        unique_years = sorted(list(set(years_to_use)))
    else:
        unique_years = sorted(list(set(years)))
    
    success_failure_counts = {year: {'SUCCESS': 0, 'FAILURE': 0} for year in unique_years}

    for key, data in res.items():
        index = int(key.split('_')[-1]) - 1
        status = res[key].get('status')

        if status == 'SUCCESS':
            success_failure_counts[params[index].years]['SUCCESS'] += 1
        elif status == 'FAILURE':
            success_failure_counts[params[index].years]['FAILURE'] += 1

    # Print the results for this storage method
    print(f"\nResults for {storage_method}:")
    for year, counts in sorted(success_failure_counts.items()):
        total = counts['SUCCESS'] + counts['FAILURE']
        if total > 0:
            success_rate = counts['SUCCESS'] / total
            print(f"  Year: {year:7d}, SUCCESS: {counts['SUCCESS']:3d}, FAILURE: {counts['FAILURE']:3d}, Rate: {success_rate:.2%}")

    all_results[storage_method] = success_failure_counts


# Create individual plots for each storage method
job_identifier = datetime.now().strftime('%Y%m%d_%H%M%S')

for storage_method, success_failure_counts in all_results.items():
    # Plotting the results
    years_list = sorted(list(success_failure_counts.keys()))
    success_rate = []
    
    for year in years_list:
        total = success_failure_counts[year]['SUCCESS'] + success_failure_counts[year]['FAILURE']
        if total > 0:
            rate = success_failure_counts[year]['SUCCESS'] / total
            # Clamp to [0, 1] to handle any rounding issues
            rate = max(0.0, min(1.0, rate))
            success_rate.append(rate)
        else:
            success_rate.append(0.0)

    plt.figure(figsize=(12, 7))
    # Plot as scatter points without lines
    plt.scatter(years_list, success_rate, s=80, alpha=0.6, color='b', edgecolors='navy', linewidth=1.5, label='Success Rate')

    # Add labels, title, and legend
    plt.xscale('log')  # Use a logarithmic scale for the x-axis
    plt.xlabel('Years (log scale)', fontsize=12)
    plt.ylabel('Success Rate', fontsize=12)
    plt.title(f'Success Rate vs. Years - Storage Method: {storage_method}', fontsize=14, fontweight='bold')
    plt.legend(fontsize=11)
    plt.grid(True, which='both', linestyle='--', linewidth=0.5)
    plt.ylim([-0.05, 1.05])

    # Save the plot as an image
    output_path = os.path.join('simulations', 'simlogs', f'sim_storage_{storage_method}_{job_identifier}.png')
    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    plt.tight_layout()
    plt.savefig(output_path, dpi=300)  # Save the plot with high resolution
    print(f"\nPlot saved as {output_path}")
    plt.close()


# Create a comparison plot with all storage methods (scatter without lines)
plt.figure(figsize=(14, 8))

colors = {'biogene': 'b', 'newstorage': 'g', 'permafrost': 'r', 'roomtemperature': 'c'}
markers = {'biogene': 'o', 'newstorage': 's', 'permafrost': '^', 'roomtemperature': 'D'}

for storage_method, success_failure_counts in all_results.items():
    years_list = sorted(list(success_failure_counts.keys()))
    success_rate = []
    
    for year in years_list:
        total = success_failure_counts[year]['SUCCESS'] + success_failure_counts[year]['FAILURE']
        if total > 0:
            rate = success_failure_counts[year]['SUCCESS'] / total
            rate = max(0.0, min(1.0, rate))
            success_rate.append(rate)
        else:
            success_rate.append(0.0)
    
    plt.scatter(years_list, success_rate, s=80, alpha=0.6, color=colors[storage_method], 
                marker=markers[storage_method], edgecolors='black', linewidth=0.5,
                label=storage_method)

plt.xscale('log')  # Use a logarithmic scale for the x-axis
plt.xlabel('Years (log scale)', fontsize=12)
plt.ylabel('Success Rate', fontsize=12)
plt.title('Success Rate vs. Years - All Storage Methods (scatter, no lines)', fontsize=14, fontweight='bold')
plt.legend(fontsize=11, loc='best')
plt.grid(True, which='both', linestyle='--', linewidth=0.5)
plt.ylim([-0.05, 1.05])

# Save the comparison plot
comparison_path = os.path.join('simulations', 'simlogs', f'sim_storage_comparison_{job_identifier}.png')
os.makedirs(os.path.dirname(comparison_path), exist_ok=True)
plt.tight_layout()
plt.savefig(comparison_path, dpi=300)
print(f"\nComparison plot saved as {comparison_path}")
plt.close()

print(f"\n{'='*60}")
print(f"All simulations completed! Results saved with identifier: {job_identifier}")
print(f"{'='*60}")
