from obspy.core import read
import obspy
import numpy as np

st=read('triangle.sac')
trace=st[0]
print(trace.stats.sampling_rate)
Tarray=trace.data
delayedTrace=np.pad(Tarray,(800,0))
paddedTrace=obspy.Trace(data=delayedTrace,header=trace.stats)
paddedTrace.write(f'padded_triangle.sac', format="sac")