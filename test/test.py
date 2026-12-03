import os, sys, json, shutil
sys.path.append('..')
from src.bioiain import log
from src.bioiain.utilities.exceptions import *
from src.bioiain.tools.CCP4.PISA import *



dataset = StructureDataset.from_list(["1I3F", "1I3G"])

for entry in dataset:

    print(len(entry.entity().clean_and_long().residues()))