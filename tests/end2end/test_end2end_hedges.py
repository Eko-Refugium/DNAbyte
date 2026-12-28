import unittest
from dnabyte.params import Params

from tests.testbase_end2end_newdata import TestBase

# Define different parameter sets for Yin-Yang encoding
params_list = [
    # Test 1: Basic - no errors, just synthesis copies
    Params(
        name='end2end_hedges_basic',
        filename='Bohemian_Rhapsody_Lyrics.txt',

        # encoding parameters
        encoding_method='hedges',
        binarization_method='default',
        
        mean=1,
        coderate = 3,
        total_strand_length = 200,
        strand_id_bytes = 2,
        strand_runout_bytes = 2,
        gc_window = 12,
        gc_max = 8,
        max_homopolymer = 4,

        # error channels
        storage_conditions=None,
        sequencing_method=None,
        clustering_method='pass_through',
        recovery_method='pass_through'
        
    ),
]

# Create a parameterized test case
def parameterized_test_generator(params):
    class ParameterizedTestBase(TestBase):
        def __init__(self, methodName='test_logic'):
            super().__init__(methodName, params=params)

    return ParameterizedTestBase

# Dynamically create test cases for each parameter set
def load_tests(loader, tests, pattern):
    suite = unittest.TestSuite()
    for params in params_list:
        test_case = parameterized_test_generator(params)
        suite.addTest(test_case('test_logic'))
    return suite

if __name__ == '__main__':
    unittest.main()
