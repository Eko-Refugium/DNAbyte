"""
SimulationSubchain: Extended simulation class supporting subchain execution and multi-variable parameter sweeps.

Features:
- Execute arbitrary contiguous pipeline segments (subchains) using intermediate data
- Generate true Cartesian product of multiple parameter lists simultaneously
- Load/save intermediate data checkpoints for efficient design space exploration
- Full compatibility with standardized data types (BinaryCode, NucleobaseCode, InSilicoDNA, ClusteredDNA)
"""

import os
import logging
import traceback
import time
import pickle
from datetime import datetime
from tqdm import tqdm
import random

from dnabyte.data_classes.base import Data
from dnabyte.data_classes.binarycode import BinaryCode
from dnabyte.data_classes.nucleobasecode import NucleobaseCode
from dnabyte.data_classes.insilicodna import InSilicoDNA
from dnabyte.data_classes.clusteredcode import ClusteredDNA

from dnabyte.encode import Encode
from dnabyte.library import Library
from dnabyte.synthesize import SimulateSynthesis
from dnabyte.store import SimulateStorage
from dnabyte.sequence import SimulateSequencing
from dnabyte.misc_err import SimulateMiscErrors
from dnabyte.params import Params
from dnabyte.binarize import Binarize
from dnabyte.cluster import Cluster
from dnabyte.consensus import Consensus


class SimulationSubchain():
    """
    Extended simulation class supporting subchain execution and multi-variable parameter sweeps.
    
    Subchain execution enables running only a contiguous subset of the 8-stage pipeline
    (binarize → encode → synthesize → store → sequence → cluster → recover → decode),
    loading intermediate data from checkpoints to avoid redundant computation.
    
    Multi-variable sweeps generate true Cartesian products of all specified parameter lists,
    enabling comprehensive design space exploration.
    """
    
    # Pipeline stage definitions: (stage_number, stage_name, input_type, output_type)
    PIPELINE_STAGES = [
        (1, 'binarize', None, BinaryCode),
        (2, 'encode', BinaryCode, NucleobaseCode),
        (3, 'synthesize', NucleobaseCode, InSilicoDNA),
        (4, 'store', InSilicoDNA, InSilicoDNA),
        (5, 'sequence', InSilicoDNA, ClusteredDNA),
        (6, 'cluster', ClusteredDNA, ClusteredDNA),
        (7, 'recover', ClusteredDNA, NucleobaseCode),
        (8, 'decode', NucleobaseCode, BinaryCode),
    ]

    def __init__(self, simulation_parameters, debug=False, checkpoint_dir='simulations/checkpoints'):
        """
        Initialize simulation environment.
        
        Args:
            simulation_parameters: List of Params objects OR single Params object
            debug: Enable debug logging
            checkpoint_dir: Directory for saving/loading intermediate data checkpoints
        """
        self.simlogger = logging.getLogger(__name__)
        self.simlogger.setLevel(logging.DEBUG)
        self.checkpoint_dir = checkpoint_dir
        os.makedirs(checkpoint_dir, exist_ok=True)
        
        # Normalize to list
        if isinstance(simulation_parameters, Params):
            self.parameters = [simulation_parameters]
        elif isinstance(simulation_parameters, list):
            self.parameters = simulation_parameters
        else:
            raise TypeError("simulation_parameters must be Params or list of Params")

        self.job_identifier = datetime.now().strftime('%Y%m%d_%H%M%S')
        log_filename = os.path.join('simulations', 'simlogs', f'job_{self.job_identifier}.log')
        os.makedirs(os.path.dirname(log_filename), exist_ok=True)
        
        self.handler = logging.FileHandler(log_filename)
        self.formatter = logging.Formatter('%(asctime)s - %(levelname)s - %(message)s')
        self.handler.setFormatter(self.formatter)
        self.simlogger.addHandler(self.handler)

    def generate_cartesian_product(self, params):
        """
        Generate true Cartesian product of all parameter list combinations.
        Uses Params.params_range() to leverage the standard parameter sweep mechanism.
        
        Args:
            params: Single Params object with parameter lists
            
        Returns:
            List of Params objects representing all combinations
        """
        return params.params_range(**params.__dict__)

    def _get_stage_index(self, stage_name):
        """Convert stage name to index (0-7 for 8 stages)."""
        stage_map = {s[1]: i for i, s in enumerate(self.PIPELINE_STAGES)}
        if stage_name not in stage_map:
            raise ValueError(f"Invalid stage: {stage_name}. Valid stages: {list(stage_map.keys())}")
        return stage_map[stage_name]

    def _save_checkpoint(self, data_obj, params_name, stage_name):
        """Save intermediate data checkpoint."""
        checkpoint_path = os.path.join(self.checkpoint_dir, f'{params_name}_after_{stage_name}.pkl')
        with open(checkpoint_path, 'wb') as f:
            pickle.dump(data_obj, f)
        self.simlogger.info(f'Checkpoint saved: {checkpoint_path}')
        return checkpoint_path

    def _load_checkpoint(self, params_name, stage_name):
        """Load intermediate data checkpoint."""
        checkpoint_path = os.path.join(self.checkpoint_dir, f'{params_name}_after_{stage_name}.pkl')
        if not os.path.exists(checkpoint_path):
            raise FileNotFoundError(f"Checkpoint not found: {checkpoint_path}")
        with open(checkpoint_path, 'rb') as f:
            data_obj = pickle.load(f)
        self.simlogger.info(f'Checkpoint loaded: {checkpoint_path}')
        return data_obj

    def run_subchain(self, start_stage='binarize', end_stage='decode', 
                     checkpoint_params_name=None, save_checkpoints=False, parallel=False):
        """
        Execute a contiguous subchain of the pipeline.
        
        Args:
            start_stage: First stage to execute (default: 'binarize')
            end_stage: Last stage to execute (default: 'decode')
            checkpoint_params_name: Name of params to load intermediate data from (for skipping early stages)
            save_checkpoints: Save intermediate data after each stage
            parallel: Enable parallel execution (not yet implemented)
            
        Returns:
            Dictionary of results keyed by parameter configuration name
        """
        start_idx = self._get_stage_index(start_stage)
        end_idx = self._get_stage_index(end_stage)
        
        if start_idx > end_idx:
            raise ValueError(f"start_stage '{start_stage}' must come before end_stage '{end_stage}'")
        
        results = {}
        counter = 1
        total_params = len(self.parameters)
        
        with tqdm(total=total_params, desc=f"Subchain {start_stage}→{end_stage}", unit="param") as pbar:
            for params in self.parameters:
                name = params.name + '_' + str(counter)
                counter += 1
                results[name] = {}
                
                if hasattr(params, 'seed') and params.seed:
                    random.seed(params.seed + counter)
                
                try:
                    self.simlogger.info('='*80)
                    self.simlogger.info(f'SUBCHAIN: {start_stage} → {end_stage}')
                    self.simlogger.info(f'CONFIGURATION: {name}')
                    self.simlogger.info(params.__str__())
                    
                    # Load intermediate data if skipping early stages
                    if start_idx > 0:
                        if checkpoint_params_name is None:
                            raise ValueError(f"Must provide checkpoint_params_name to load data for start_stage='{start_stage}'")
                        stage_before = self.PIPELINE_STAGES[start_idx - 1][1]
                        data_current = self._load_checkpoint(checkpoint_params_name, stage_before)
                        self.simlogger.info(f'Loaded checkpoint: {stage_before} → {type(data_current).__name__}')
                    else:
                        data_current = None
                    
                    # Execute stages in the subchain
                    for stage_idx in range(start_idx, end_idx + 1):
                        stage_num, stage_name, input_type, output_type = self.PIPELINE_STAGES[stage_idx]
                        
                        self.simlogger.info(f'\nSTAGE {stage_num}: {stage_name.upper()}')
                        start_time = time.time()
                        
                        try:
                            if stage_name == 'binarize':
                                bin_proc = Binarize(params)
                                if hasattr(params, 'file_paths') and params.file_paths:
                                    file_paths = ['./tests/testfiles/' + fp for fp in params.file_paths]
                                elif hasattr(params, 'filename'):
                                    file_paths = ['./tests/testfiles/' + params.filename]
                                else:
                                    raise ValueError("params must have 'file_paths' or 'filename'")
                                data_obj = Data(file_paths=file_paths)
                                data_current = bin_proc.binarize(data_obj)
                                info = {'length_bitstream': len(data_current.data)}
                                
                            elif stage_name == 'encode':
                                coder = Encode(params, logger=self.simlogger)
                                data_current, info = coder.encode(data_current)
                                
                            elif stage_name == 'synthesize':
                                if params.synthesis_method is not None:
                                    syn = SimulateSynthesis(params, logger=self.simlogger)
                                    data_current, info = syn.simulate(data_current)
                                    total_dna_length = sum(len(seq) for seq in data_current.data)
                                    info['total_dna_length'] = total_dna_length
                                else:
                                    self.simlogger.info('SKIP: synthesis_method is None')
                                    if not isinstance(data_current, InSilicoDNA):
                                        data_current = InSilicoDNA(data_current.data)
                                    info = {}
                                    
                            elif stage_name == 'store':
                                if params.storage_conditions is not None:
                                    sto = SimulateStorage(params, logger=self.simlogger)
                                    data_current, info = sto.simulate(data_current)
                                else:
                                    self.simlogger.info('SKIP: storage_conditions is None')
                                    info = {}
                                    
                            elif stage_name == 'sequence':
                                seq = SimulateSequencing(params, logger=self.simlogger)
                                data_current, info = seq.simulate(data_current)
                                
                            elif stage_name == 'cluster':
                                cluster = Cluster(params, logger=self.simlogger)
                                data_current, info = cluster.cluster(data_current)
                                
                            elif stage_name == 'recover':
                                consensus = Consensus(params, logger=self.simlogger)
                                data_current, info = consensus.consensus(data_current)
                                
                            elif stage_name == 'decode':
                                # Decode: reverse of binarize (not typically used in pipelines, placeholder)
                                info = {}
                            
                            duration = time.time() - start_time
                            info['duration'] = duration
                            
                            self.simlogger.info(f'STATUS: SUCCESS')
                            self.simlogger.info(f'DURATION: {duration:.2f}s')
                            self.simlogger.info(f'OUTPUT TYPE: {type(data_current).__name__}')
                            
                            # Save checkpoint if requested
                            if save_checkpoints:
                                self._save_checkpoint(data_current, name, stage_name)
                            
                            results[name][f'step{stage_num}'] = info
                            
                        except Exception as e:
                            self.simlogger.error(f'STATUS: FAILURE in {stage_name}')
                            self.simlogger.error(f'ERROR: {str(e)}')
                            self.simlogger.error(traceback.format_exc())
                            results[name]['status'] = 'FAILURE'
                            break
                    
                    if results[name].get('status') != 'FAILURE':
                        results[name]['status'] = 'SUCCESS'
                    
                except Exception as e:
                    self.simlogger.error(f'CRITICAL ERROR: {str(e)}')
                    self.simlogger.error(traceback.format_exc())
                    results[name]['status'] = 'FAILURE'
                
                pbar.update(1)
        
        self.simlogger.info(f'\nSubchain execution complete. Results: {results}')
        return results

    def run(self, start_stage='binarize', end_stage='decode', 
            save_checkpoints=False, parallel=False):
        """
        Execute full pipeline (all stages) or specified subchain.
        Wrapper for backward compatibility.
        
        Args:
            start_stage: First stage to execute
            end_stage: Last stage to execute
            save_checkpoints: Save intermediate checkpoints
            parallel: Enable parallel execution (not yet implemented)
            
        Returns:
            Dictionary of results
        """
        return self.run_subchain(start_stage=start_stage, end_stage=end_stage,
                                 save_checkpoints=save_checkpoints, parallel=parallel)

    @staticmethod
    def run_with_cartesian_sweep(params, start_stage='binarize', end_stage='decode',
                                  save_checkpoints=False):
        """
        Convenience method: use Params.params_range() to generate Cartesian product and execute.
        
        Args:
            params: Params object with parameter lists for sweeping
            start_stage: First stage to execute
            end_stage: Last stage to execute
            save_checkpoints: Save intermediate checkpoints
            
        Returns:
            Dictionary of results from all parameter combinations
        """
        param_list = params.params_range(**params.__dict__)
        sim = SimulationSubchain(param_list)
        return sim.run_subchain(start_stage=start_stage, end_stage=end_stage,
                               save_checkpoints=save_checkpoints)
