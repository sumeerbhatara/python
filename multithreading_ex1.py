# -*- coding: utf-8 -*-
"""
Created on Tue Apr 14 17:29:02 2020

@author: Steradian
"""

import urllib.request
from multiprocessing.dummy import Pool as ThreadPool
import time

urls = [
  'http://www.python.org',
  'http://www.python.org/about/',
  'http://www.onlamp.com/pub/a/python/2003/04/17/metaclasses.html',
  'http://www.python.org/doc/',
  'http://www.python.org/download/',
  'http://www.python.org/getit/',
  'http://www.python.org/community/',
  'https://wiki.python.org/moin/',
]

# Make the Pool of workers
pool = ThreadPool(8)

t1 = time.time()
# Open the URLs in their own threads
# and return the results
results = pool.map(urllib.request.urlopen, urls)

# Close the pool and wait for the work to finish
pool.close()
pool.join()

t2 = time.time()

print('Time for completion is {}'.format(t2-t1))