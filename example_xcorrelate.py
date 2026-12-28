import obspy
from obspy.signal.cross_correlation import correlate_template
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import hilbert
from getPhases import calcSKSSlow
from obspy.io.sac.sactrace import SACTrace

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

arrivaltimes=calcSKSSlow(sac1.gcarc,(sac1.evdp)/1000)
for arr in arrivaltimes.arrivals:
    if arr.phase == 'SKS':
        SKSarrivalTime=arr.time
    if arr.phase == 'SKKS':
        SKKSarrivalTime=arr.time

templateSKS=st1[0].slice(origintime+SKSarrivalTime-5,origintime+SKSarrivalTime+15)

st2=obspy.read('200910072141.TA.426A.BHR.sac')
st2.detrend()
st2.taper(max_percentage=0.01, type="hann")
st2.filter("bandpass", freqmin=0.04, freqmax=.25, corners=4,zerophase=True)
trace2=obspy.Trace(data=np.imag(hilbert(st2[0].data)),header=st2[0].stats)
trace2Cut=trace2.slice(origintime+SKKSarrivalTime-10,origintime+SKKSarrivalTime+30)

print(st2[0].stats)

cc=correlate_template(trace2Cut,templateSKS,method='fft')
index=np.argmax(cc)
position=index*(1/trace2.stats.sampling_rate)
templatePosition=templateSKS.stats.starttime-trace2Cut.stats.starttime
timeshift=position-templatePosition


st3=obspy.read('200910072141.TA.426A.BHR.sac')
st3.detrend()
st3.taper(max_percentage=0.01, type="hann")
st3.filter("bandpass", freqmin=0.04, freqmax=.25, corners=4,zerophase=True)
trace2=obspy.Trace(data=np.imag(hilbert(st2[0].data)),header=st2[0].stats)
trace2Cut=trace2.slice(origintime+startCut,origintime+endCut)


# print(f'we should only shift the traces by {peakshift*(1/trace2.stats.sampling_rate)}')
print(f'we must shift trace 1 by {timeshift}s to get trace 2')
fig,(ax1,ax2)=plt.subplots(2,1)
plt.title(f'we must move template {timeshift}s')
ax1.plot(trace1Cut.times(reftime=origintime), trace1Cut.data, c='gray')
ax1.plot(templateSKS.times(reftime=origintime), templateSKS.data, c='pink')
ax2.plot(trace2Cut.times(reftime=origintime),trace2Cut.data,'gray')
ax2.plot(templateSKS.times(reftime=origintime)+timeshift, templateSKS.data, c='pink')
#plt.show()
plt.savefig(f'SKS_SKKS_crosscorrelate', dpi=900, bbox_inches='tight', pad_inches=0.1)