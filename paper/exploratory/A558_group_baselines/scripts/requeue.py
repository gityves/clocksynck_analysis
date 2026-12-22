"""A558: repeat runs that failed for a reason fixed in the script. python requeue.py <version:design> ... (waits for a free slot)."""
import sys
import time

import dispatch
import dispatch_matched

for item in sys.argv[1:]:
    while dispatch_matched.runs_alive() >= 7:
        time.sleep(15)
    dispatch.start(tuple(item.split(":")))
    time.sleep(10)
