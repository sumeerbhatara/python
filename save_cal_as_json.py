# -*- coding: utf-8 -*-
"""
Created on Tue Aug  9 23:44:59 2022

@author: sumeerb
"""

import json
from json import JSONEncoder
import numpy as np

class NumpyArrayEncoder(json.JSONEncoder):
    def default(self, obj):
        if isinstance(obj, np.integer):
            return int(obj)
        elif isinstance(obj, np.floating):
            return float(obj)
        elif isinstance(obj, np.ndarray):
            return obj.tolist()
        else:
            return super(NumpyArrayEncoder, self).default(obj)

numpyArrayOne = np.array([[11 ,22, 33], [44, 55, 66], [77, 88, 99]])
numpyArrayTwo = np.array([[51, 61, 91], [121 ,118, 127]])

# Serialization
numpyData = {"version": "0.1.1", "calmat": numpyArrayOne, "boresightCal": numpyArrayTwo}

with open("numpyData.json", "w") as write_file:
    json.dump(numpyData, write_file, cls=NumpyArrayEncoder)

with open("numpyData.json", "r") as read_file:
    print("Converting JSON encoded data into Numpy array")
    decodedArray = json.load(read_file)