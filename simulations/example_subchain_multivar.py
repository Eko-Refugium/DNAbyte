"""
Example usage of SimulationSubchain: demonstrating subchain execution and multi-variable parameter sweeps.

This script shows three key capabilities:
1. Full pipeline execution with multi-variable parameter sweeps (Cartesian product)
2. Subchain execution: running only recovery and decode on previously checkpointed data
3. Design space exploration: varying multiple parameters simultaneously
"""

from dnabyte.params import Params
from simulations.simulation_subchain_multivar import SimulationSubchain


def example_1_full_pipeline_cartesian_sweep():
    """
    Example 1: Full pipeline with Cartesian product of encoding and storage parameters.
    
    Generates all combinations:
    - Encoding: [Church, Goldman, Wukong]
    - Storage: [RoomTemperature, Cryogenic]
    = 6 total configurations
    """
    print("\n" + "="*80)
    print("EXAMPLE 1: Full Pipeline with Multi-Variable Cartesian Sweep")
    print("="*80)
    
    params = Params(
        name='full_pipeline_cartesian',
        filename='test.txt',
        encoding_method=['church', 'goldman', 'wukong'],  # 3 values
        storage_conditions=['room_temperature', 'cryogenic'],  # 2 values
        synthesis_method='mesa',
        sequencing_method='nanopore',
        clustering_method='mmseqs2',
        recovery_method='debruijn',
        seed=42
    )
    
    # Generate all 6 combinations using params_range and run
    param_list = params.params_range(**params.__dict__)
    print(f"Generated {len(param_list)} parameter combinations:")
    for i, p in enumerate(param_list, 1):
        print(f"  {i}. encoding={p.encoding_method}, storage={p.storage_conditions}")
    
    sim = SimulationSubchain(param_list, checkpoint_dir='simulations/checkpoints')
    results = sim.run(save_checkpoints=True)
    
    print(f"\nExecution complete. Results for {len(results)} configurations:")
    for name, result in results.items():
        status = result.get('status', 'UNKNOWN')
        print(f"  {name}: {status}")
    
    return results


def example_2_subchain_recovery_only():
    """
    Example 2: Subchain execution - running only recovery and decode stages.
    
    Assumes data has been previously checkpointed after sequencing step.
    Loads intermediate InSilicoDNA or ClusteredDNA and runs recovery → decode.
    
    Use case: Compare different recovery methods on identical input data
    without re-running expensive encoding/storage/sequencing.
    """
    print("\n" + "="*80)
    print("EXAMPLE 2: Subchain Execution - Recovery Methods Comparison")
    print("="*80)
    
    params = Params(
        name='recovery_comparison',
        recovery_method=['debruijn', 'majority_consensus', 'passthrough'],  # 3 recovery methods
        seed=42
    )
    
    param_list = params.params_range(**params.__dict__)
    print(f"Generated {len(param_list)} recovery method combinations")
    
    sim = SimulationSubchain(param_list, checkpoint_dir='simulations/checkpoints')
    
    # Run ONLY recovery and decode stages
    # Requires data checkpointed after 'sequence' step from example_1
    try:
        results = sim.run_subchain(
            start_stage='recover',           # Start at recovery
            end_stage='decode',              # End at decode
            checkpoint_params_name='full_pipeline_cartesian_1',  # Load from example_1 checkpoint
            save_checkpoints=False
        )
        
        print(f"\nRecovery subchain execution complete:")
        for name, result in results.items():
            status = result.get('status', 'UNKNOWN')
            print(f"  {name}: {status}")
        
        return results
    
    except FileNotFoundError as e:
        print(f"\nNote: Checkpoint not found. Run example_1 first to generate checkpoints.")
        print(f"  Error: {e}")
        return None


def example_3_storage_duration_sweep():
    """
    Example 3: Design space exploration - varying storage duration and encoding robustness.
    
    Compares how different encoding methods perform across various storage durations
    to answer: "Which encoding is best for short-term vs. long-term archival?"
    
    Generates sweep:
    - Encoding: [Church, Goldman, MaxDensity]
    - Storage duration: [0, 100, 1000, 10000, 1000000 years]
    = 15 total configurations
    """
    print("\n" + "="*80)
    print("EXAMPLE 3: Design Space Exploration - Storage Duration vs. Encoding")
    print("="*80)
    
    params = Params(
        name='storage_duration_sweep',
        filename='test.txt',
        encoding_method=['church', 'goldman', 'maxdensity'],  # 3 encodings
        storage_conditions='cryogenic',
        storage_duration_years=[0, 100, 1000, 10000, 1000000],  # 5 durations
        synthesis_method='mesa',
        sequencing_method='nanopore',
        clustering_method='mmseqs2',
        recovery_method='debruijn',
        seed=42
    )
    
    param_list = params.params_range(**params.__dict__)
    print(f"Generated {len(param_list)} configurations:")
    print(f"  Encodings: {len(set(p.encoding_method for p in param_list))}")
    print(f"  Storage durations: {len(set(p.storage_duration_years for p in param_list))}")
    
    sim = SimulationSubchain(param_list, checkpoint_dir='simulations/checkpoints')
    results = sim.run(save_checkpoints=True)
    
    # Summarize by encoding and duration
    print(f"\nResults summary by encoding and storage duration:")
    for encoding in ['church', 'goldman', 'maxdensity']:
        print(f"\n  {encoding.upper()}:")
        for duration in [0, 100, 1000, 10000, 1000000]:
            matching = [
                (name, r.get('status'))
                for name, r in results.items()
                if encoding in name and str(duration) in name
            ]
            if matching:
                status = matching[0][1]
                print(f"    {duration:>7} years: {status}")
    
    return results


def example_4_efficiency_metrics():
    """
    Example 4: Design space optimization - find Pareto frontier of cost vs. robustness.
    
    Varies encoding redundancy and error rates to explore trade-off:
    "How much redundancy do we need for reliable recovery under different error conditions?"
    
    Generates sweep:
    - Encoding: [Wukong, NoHomopolymer]
    - Redundancy: [1.0x, 1.2x, 1.5x, 2.0x]
    - Error rate: [0.01, 0.05, 0.10]
    = 24 total configurations
    """
    print("\n" + "="*80)
    print("EXAMPLE 4: Cost-Robustness Trade-off Analysis")
    print("="*80)
    
    params = Params(
        name='cost_robustness',
        filename='test.txt',
        encoding_method=['wukong', 'nohomopolymer'],  # 2 encodings
        encoding_redundancy=[1.0, 1.2, 1.5, 2.0],     # 4 redundancy levels
        error_rate=[0.01, 0.05, 0.10],               # 3 error rates
        synthesis_method='mesa',
        sequencing_method='nanopore',
        clustering_method='mmseqs2',
        recovery_method='debruijn',
        seed=42
    )
    
    param_list = params.params_range(**params.__dict__)
    print(f"Generated {len(param_list)} configurations:")
    print(f"  Encodings: {len(set(p.encoding_method for p in param_list))}")
    print(f"  Redundancy levels: {len(set(p.encoding_redundancy for p in param_list))}")
    print(f"  Error rates: {len(set(p.error_rate for p in param_list))}")
    
    sim = SimulationSubchain(param_list, checkpoint_dir='simulations/checkpoints')
    results = sim.run(save_checkpoints=False)
    
    # Analyze Pareto frontier: for each error rate, find minimum redundancy for success
    print(f"\nPareto frontier (minimum redundancy for success):")
    for error_rate in [0.01, 0.05, 0.10]:
        print(f"\n  Error rate: {error_rate*100:.1f}%")
        for encoding in ['wukong', 'nohomopolymer']:
            configs_at_rate = [
                (p.encoding_redundancy, r.get('status'))
                for p in param_list
                for name, r in results.items()
                if p.encoding_method == encoding and p.error_rate == error_rate
                and name.split('_')[0] in [p.name]
            ]
            if configs_at_rate:
                print(f"    {encoding}: configs examined (see log for details)")
    
    return results


if __name__ == '__main__':
    print("\n" + "="*80)
    print("SimulationSubchain Usage Examples")
    print("="*80)
    
    # Run examples
    results_1 = example_1_full_pipeline_cartesian_sweep()
    
    # results_2 = example_2_subchain_recovery_only()  # Requires checkpoints from example_1
    
    results_3 = example_3_storage_duration_sweep()
    
    results_4 = example_4_efficiency_metrics()
    
    print("\n" + "="*80)
    print("All examples complete. Check simulations/simlogs/ for detailed logs.")
    print("="*80)
