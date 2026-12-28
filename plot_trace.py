import obspy
import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import hilbert
from obspy.io.sac.sactrace import SACTrace
from getPhases import calcSKSSlow
from matplotlib.dates import date2num

startCut=1400
endCut=1600

st1=obspy.read('200910072141.TA.426A.BHR.sac')
sac1=SACTrace.from_obspy_trace(st1[0])
origintime=sac1.reftime+sac1.o
st1.detrend()
st1.taper(max_percentage=0.01, type="hann")
st1.filter("bandpass", freqmin=0.04, freqmax=.25, corners=4,zerophase=True)
trace1=st1[0]
trace1Cut=st1[0].slice(origintime+startCut,origintime+endCut)


st2=obspy.read('200910072141.TA.426A.BHR.sac')
st2.detrend()
st2.taper(max_percentage=0.01, type="hann")
st2.filter("bandpass", freqmin=0.04, freqmax=.25, corners=4,zerophase=True)
trace2=obspy.Trace(data=np.imag(hilbert(st2[0].data)),header=st2[0].stats)
trace2Cut=trace2.slice(origintime+startCut,origintime+endCut)

st3=obspy.read('200910072141.TA.426A.BHR.sac.cut')
st3.detrend()
st3.taper(max_percentage=0.01, type="hann")
st3.filter("bandpass", freqmin=0.04, freqmax=.25, corners=4,zerophase=True)
sac3=SACTrace.from_obspy_trace(st3[0])
arrivaltimes=calcSKSSlow(sac1.gcarc,(sac1.evdp)/1000)

for arr in arrivaltimes.arrivals:
    if arr.phase == 'SKS':
        SKSarrivalTime=arr.time
    if arr.phase == 'SKKS':
        SKKSarrivalTime=arr.time

templateSKS=st3[0].slice(origintime+SKSarrivalTime-5,origintime+SKSarrivalTime+15)
templateSKKS=st3[0].slice(origintime+SKKSarrivalTime-5,origintime+SKKSarrivalTime+15)
fig,(ax1,ax2,ax3)=plt.subplots(3,1)
ax1.plot(trace1Cut.times(reftime=origintime), trace1Cut.data, c='gray')
ax1.plot(templateSKS.times(reftime=origintime), templateSKS.data, c='pink')
ax1.plot(templateSKKS.times(reftime=origintime), templateSKKS.data, c='pink')
ax2.plot(trace2Cut.times(),trace2Cut.data,'gray')
ax3.plot(st3[0].times(),st3[0].data,c='gray')
for arr in arrivaltimes.arrivals:
    ax3.axvline((origintime+arr.time-trace1Cut.stats.starttime))
plt.show()