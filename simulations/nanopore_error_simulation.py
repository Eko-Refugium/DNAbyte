import os
import string
import random
import numpy as np
import matplotlib.pyplot as plt

from dnabyte.data_classes.insilicodna import InSilicoDNA
from dnabyte.encode import Encode
from dnabyte.params import Params
from dnabyte.sequence import SimulateSequencing
from dnabyte.store import SimulateStorage
from dnabyte.synthesize import SimulateSynthesis
from simulations.simulation import Simulation
from dnabyte.binarize import Binarize
from dnabyte.data_classes import Data


# ============================================================
# Create a random input file
# ============================================================

def create_random_file(output_path: str, size_bytes: int = 500):
    """Create a random text file for encoding."""
    content = ''.join(
        random.choices(
            string.ascii_letters + string.digits + ' \n',
            k=size_bytes
        )
    )

    directory = os.path.dirname(output_path)
    if directory:
        os.makedirs(directory, exist_ok=True)

    with open(output_path, 'w') as f:
        f.write(content)

    return output_path


# ============================================================
# Check whether encoding/decoding succeeds
# ============================================================

def one_sim(encoding, params):

    try:
        print(f"Running simulation for encoding: {encoding}")

        sim = Simulation([params])
        run = sim.run(paralel=False)

        for key, result in run.items():

            if result.get('status') == 'SUCCESS':
                print(f"Simulation for {encoding} succeeded.")
                return True

            elif result.get('status') == 'FAILURE':
                raise RuntimeError(
                    f"Simulation for {encoding} failed: "
                    f"{result.get('error')}"
                )

    except Exception as e:
        print(f"Error during simulation for {encoding}: {e}")
        return False


# ============================================================
# Default parameters for each encoding
# ============================================================

def default_values_of_encoding(encoding):

    if encoding == 'yinyang':
        return {
            'name': 'yy_default',
            'sequence_length': 200,
            'encoding_method': 'yinyang',
            'max_homopolymer': 3,
            'max_content': 0.6,
        }

    elif encoding == 'goldman':
        return {
            'name': 'goldman_default',
            'sequence_length': 200,
            'encoding_method': 'goldman',
        }

    elif encoding == 'church':
        return {
            'name': 'church_default',
            'sequence_length': 200,
            'encoding_method': 'church',
            'rs_num': 5,
            'max_homopolymer': 3,
            'add_redundancy': False,
            'add_primer': False,
        }

    elif encoding == 'gcplus':
        return {
            'name': 'gcplus_default',
            'sequence_length': 200,
            'encoding_method': 'gcplus',
            'gcplus_k': 168,
            'gcplus_l': 8,
            'gcplus_c1': 8,
            'barcode_length': 0,
            'left_primer': '',
            'right_primer': '',
        }

    elif encoding == 'max_density':
        return {
            'name': 'max_density_default',
            'codeword_length': 200,
            'sequence_length': 200,
            'encoding_method': 'max_density',
            'max_homopolymer': 3,
            'dna_barcode_length': 8,
            'codeword_maxlength_positions': 8,
            'outer_error_correction': 'reedsolomon',
            'inner_error_correction': None,
            'reed_solo_percentage': 0.8,
            'percent_of_symbols': 1,
            'ltcode_header': 20,
        }

    elif encoding == 'no_homopolymer':
        return {
            'name': 'no_homopolymer_default',
            'codeword_length': 200,
            'sequence_length': 200,
            'encoding_method': 'no_homopolymer',
            'max_homopolymer': 3,
            'dna_barcode_length': 8,
            'codeword_maxlength_positions': 8,
            'outer_error_correction': 'reedsolomon',
            'inner_error_correction': None,
            'reed_solo_percentage': 0.8,
            'percent_of_symbols': 1,
            'ltcode_header': 20,
        }

    elif encoding == 'wukong':
        return {
            'name': 'wukong_default',
            'sequence_length': 200,
            'encoding_method': 'wukong',
            'max_homopolymer': 3,
            'min_gc_content': 0.4,
            'max_gc_content': 0.6,
            'rule_num': 1,
            'rs_num': 5,
            'add_redundancy': False,
            'add_primer': False,
        }

    elif encoding == 'hedges':
        return {
            'name': 'hedges_default',
            'sequence_length': 200,
            'encoding_method': 'hedges',
            'max_homopolymer': 3,
            'gc_max': 8,
            'gc_window': 12,
            'hedges_coderate': 3,
            'kmer_size_cluster': 180,
        }

    else:
        raise ValueError(f"Unknown encoding: {encoding}")


# ============================================================
# Default parameters for each sequencing technology
# ============================================================

def sequencing_method_params(method):
    """Get parameters for different sequencing technologies.
    
    Allowed MESA sequencing IDs: 41, 40, 37, 36, 39, 38, 35
    """
    
    if method == 'mesa':
        return {
            'sequencing_method': 'mesa',
            'mesa_sequencing_mean': 10,
            'mesa_sequencing_id': 39
        }
    
    else:
        raise ValueError(f"Unknown sequencing method: {method}. Allowed: mesa")


# ============================================================
# Nanopore sequencing simulation
# ============================================================

def nanopore_simulation(encoding, params):

    path = create_random_file(
        './tests/testfiles/random_input.txt',
        size_bytes=500
    )

    params.filename = path

    binarizer = Binarize(params)

    if hasattr(params, 'file_paths') and params.file_paths:
        file_paths = [
            './tests/testfiles/' + fp
            for fp in params.file_paths
        ]

    elif hasattr(params, 'filename'):
        file_paths = [params.filename]

    else:
        raise ValueError(
            "params must have either 'file_paths' or 'filename'"
        )

    # --------------------------------------------------------
    # Binarization
    # --------------------------------------------------------

    data_obj = Data(file_paths=file_paths)
    binary_code = binarizer.binarize(data_obj)

    # --------------------------------------------------------
    # Encoding
    # --------------------------------------------------------

    coder = Encode(params)
    data_enc, info = coder.encode(binary_code)

    # --------------------------------------------------------
    # Synthesis
    # --------------------------------------------------------

    syn = SimulateSynthesis(params)
    data_syn, info = syn.simulate(data_enc)

    # --------------------------------------------------------
    # Storage
    # --------------------------------------------------------

    sto = SimulateStorage(params)
    data_sto, info = sto.simulate(data_syn)

    # --------------------------------------------------------
    # Sequencing
    # --------------------------------------------------------

    seq = SimulateSequencing(params)
    data_seq, info = seq.simulate(data_sto)

    # --------------------------------------------------------
    # Calculate total number of sequenced base pairs
    # --------------------------------------------------------

    total_bp = 0

    for strand in data_seq.data:

        # If the strands are strings
        if isinstance(strand, str):
            total_bp += len(strand)

        # If they are objects with a sequence attribute
        elif hasattr(strand, 'sequence'):
            total_bp += len(strand.sequence)

        # Fallback
        else:
            total_bp += len(strand)

    data_seq = InSilicoDNA(data_seq.data)

    return data_seq, info, total_bp


# ============================================================
# Main program
# ============================================================

if __name__ == '__main__':

    encodings = [
        'goldman',
        'church',
        'gcplus',
        'max_density',
        'no_homopolymer',
        'wukong',
        'yinyang',
        'hedges'
    ]

    # Choose which sequencing technologies to test
    # Allowed MESA IDs: 41, 40, 37, 36, 39, 38, 35
    # Note: nanopore and illumina don't have detailed error tracking
    sequencing_methods = [
        'mesa'
    ]

    base_params = {
        'filename': 'Bohemian_Rhapsody_Lyrics.txt',
        'binarization_method': 'default',
        'synthesis_method': 'nosynthpoly',
        'sequencing_method': None,
        'mean': 1,
        'recovery_method': 'pass_through',
        'min_coverage': 1,
        'clustering_method': 'pass_through',
        'storage_conditions': None,
        'kmer_seed': 42,
    }

    nanopore_ids = [39, 40]

    defaultparams = {}

    # ========================================================
    # Create Params objects
    # ========================================================

    for encoding in encodings:

        parameters = base_params.copy()
        parameters.update(default_values_of_encoding(encoding))

        print(f"\nParameters for {encoding}:")
        print(parameters)

        defaultparams[encoding] = Params(**parameters)

    # ========================================================
    # Test successful encoding/decoding
    # ========================================================

    simulation_results = {}

    for encoding in encodings:
        simulation_results[encoding] = one_sim(
            encoding,
            defaultparams[encoding]
        )

    print("\nSimulation results:")
    print(simulation_results)
# ============================================================
# Nanopore simulations - all MESA variants, nanopore, illumina
# ============================================================

allowed_mesa_ids = [40, 37, 36, 39, 38, 35]  # All allowed MESA sequencing IDs
num_runs = 50

# Structure:
#
# percent_error_counts_per_error_type[sequencing_method][mesa_id_or_none][encoding]["insertions"]
#
percent_error_counts_per_error_type = {}
nanopore_totals = {}
info = {}

print("\n" + "="*70)
print("STARTING SEQUENCING SIMULATIONS")
print("="*70)

for sequencing_method in sequencing_methods:
    
    # Determine which variants to test
    if sequencing_method == 'mesa':
        method_variants = allowed_mesa_ids
    else:
        method_variants = [None]  # Single run for nanopore and illumina
    
    percent_error_counts_per_error_type[sequencing_method] = {}
    nanopore_totals[sequencing_method] = {}
    info[sequencing_method] = {}
    
    for method_variant in method_variants:
        
        if sequencing_method == 'mesa':
            print(f"\n--- Testing MESA with ID {method_variant} ---")
            variant_key = method_variant
        else:
            print(f"\n--- Testing {sequencing_method.upper()} ---")
            variant_key = None
        
        percent_error_counts_per_error_type[sequencing_method][variant_key] = {}
        nanopore_totals[sequencing_method][variant_key] = {}
        info[sequencing_method][variant_key] = {}

        for encoding in encodings:

            if sequencing_method == 'mesa':
                print(f"\n  Running {encoding} with MESA ID {method_variant}")
            else:
                print(f"\n  Running {encoding} with {sequencing_method}")

            # Get sequencing parameters
            seq_params = sequencing_method_params(sequencing_method)
            
            # For mesa, set the specific mesa ID
            if sequencing_method == 'mesa':
                seq_params['mesa_sequencing_id'] = method_variant

            # Merge with encoding params
            for key, value in seq_params.items():
                setattr(defaultparams[encoding], key, value)

            # Recreate Params object to ensure all params are valid
            defaultparams[encoding] = Params(
                **defaultparams[encoding].__dict__
            )

            # Accumulate results from runs
            total_insertions = 0
            total_deletions = 0
            total_substitutions = 0
            total_bp = 0

            for j in range(num_runs):

                print(
                    f"    Run {j + 1}/{num_runs}",
                    end='\r'
                )

                try:
                    _, run_info, run_total_bp = nanopore_simulation(
                        encoding,
                        defaultparams[encoding]
                    )

                    # Save info
                    info[sequencing_method][variant_key][encoding] = run_info

                    # Add errors
                    total_insertions += run_info.get(
                        'total_insertions', 0
                    )

                    total_deletions += run_info.get(
                        'total_deletions', 0
                    )

                    total_substitutions += run_info.get(
                        'total_substitutions', 0
                    )

                    # Add total sequenced bp
                    total_bp += run_total_bp
                    
                except Exception as e:
                    print(f"    Error in run {j + 1}: {e}")
                    continue

            print()  # New line after progress

            # Store raw totals
            nanopore_totals[sequencing_method][variant_key][encoding] = {
                'insertions': total_insertions,
                'deletions': total_deletions,
                'substitutions': total_substitutions,
                'total_bp': total_bp
            }

            # Calculate percentage relative to TOTAL bp
            if total_bp > 0:

                percent_error_counts_per_error_type[
                    sequencing_method
                ][variant_key][encoding] = {

                    'insertions': (
                        total_insertions / total_bp
                    ) * 100,

                    'deletions': (
                        total_deletions / total_bp
                    ) * 100,

                    'substitutions': (
                        total_substitutions / total_bp
                    ) * 100
                }

            else:

                percent_error_counts_per_error_type[
                    sequencing_method
                ][variant_key][encoding] = {
                    'insertions': 0,
                    'deletions': 0,
                    'substitutions': 0
                }


# ============================================================
# Print results for all sequencing methods
# ============================================================

# ============================================================
# Print results for all sequencing methods
# ============================================================

for sequencing_method in sequencing_methods:

    if sequencing_method == 'mesa':
        method_variants = allowed_mesa_ids
    else:
        method_variants = [None]
    
    for variant_key in method_variants:
        
        print(
            f"\n{'='*70}"
        )

        if sequencing_method == 'mesa':
            print(
                f"Results: {sequencing_method.upper()} ID {variant_key}"
            )
        else:
            print(
                f"Results: {sequencing_method.upper()}"
            )

        print(
            f"{'='*70}"
        )

        for encoding in encodings:
            
            if encoding not in percent_error_counts_per_error_type[sequencing_method][variant_key]:
                print(f"\n{encoding}: No data")
                continue

            percentages = (
                percent_error_counts_per_error_type[
                    sequencing_method
                ][variant_key][encoding]
            )

            print(f"\n{encoding}")

            print(
                f"  Insertions:    {percentages['insertions']:8.4f}%"
            )

            print(
                f"  Deletions:     {percentages['deletions']:8.4f}%"
            )

            print(
                f"  Substitutions: {percentages['substitutions']:8.4f}%"
            )


# ============================================================
# ============================================================
# Plot: MESA sequencing error rates (6 valid MESA IDs)
# ============================================================

x = np.arange(len(encodings))
width = 0.15

# Create subplots for each MESA ID (6 total, so 2 rows x 3 cols)
fig, axes = plt.subplots(2, 3, figsize=(16, 10))
fig.suptitle('MESA Sequencing Error Rates (All Valid IDs)', fontsize=14, fontweight='bold')

for idx, mesa_id in enumerate(allowed_mesa_ids):
    row = idx // 3
    col = idx % 3
    ax = axes[row, col]
    
    insertions = [
        percent_error_counts_per_error_type['mesa'][mesa_id][e]['insertions']
        if e in percent_error_counts_per_error_type['mesa'][mesa_id]
        else 0
        for e in encodings
    ]

    deletions = [
        percent_error_counts_per_error_type['mesa'][mesa_id][e]['deletions']
        if e in percent_error_counts_per_error_type['mesa'][mesa_id]
        else 0
        for e in encodings
    ]

    substitutions = [
        percent_error_counts_per_error_type['mesa'][mesa_id][e]['substitutions']
        if e in percent_error_counts_per_error_type['mesa'][mesa_id]
        else 0
        for e in encodings
    ]

    ax.bar(x - width, insertions, width, label='Insertions', alpha=0.6, color='#FF6B6B')
    ax.bar(x, deletions, width, label='Deletions', alpha=0.6, color='#4ECDC4')
    ax.bar(x + width, substitutions, width, label='Substitutions', alpha=0.6, color='#FFE66D')

    ax.set_xlabel('Encoding', fontsize=9)
    ax.set_ylabel('Error Rate (%)', fontsize=9)
    ax.set_title(f'MESA ID {mesa_id}', fontsize=10, fontweight='bold')
    ax.set_xticks(x)
    ax.set_xticklabels(encodings, rotation=45, ha='right', fontsize=8)
    ax.tick_params(axis='y', labelsize=8)
    ax.legend(fontsize=8, loc='upper left', framealpha=0.6)
    ax.grid(axis='y', alpha=0.3, linestyle='--')
    ax.set_axisbelow(True)

plt.tight_layout()
plt.savefig('mesa_sequencing_error_rates.png', dpi=600, bbox_inches='tight')
plt.savefig('mesa_sequencing_error_rates.pdf', dpi=600, bbox_inches='tight')
plt.show()

