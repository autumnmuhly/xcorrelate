import obspy
from obspy.signal.cross_correlation import correlate_template
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import hilbert
from getPhases import calcSKSSlow
from obspy.io.sac.sactrace import SACTrace
from datetime import datetime, timedelta
from obspy import UTCDateTime

data=np.loadtxt('FILT_SKKKS_20260222_1657_0.04_0.2Hz_60samps_Rcomp_TVSBbase_gridnum4_275.4_-94_U3.50_B-82.00_-1amp.xy')
gcarc=256.7
evtdepth=629
arcType='major'
time=data[:,0]
amp=data[:,2]
date='2022-06-08T00:55:46.77'
dateTime=datetime.strptime(date,'%Y-%m-%dT%H:%M:%S.%f')
traceStart=dateTime+timedelta(seconds=np.min(time))
header={'starttime':traceStart,'sampling_rate':40.0}
trace1SKKKS=obspy.Trace(data=amp,header=header)
arrivaltimes=calcSKSSlow(gcarc,(evtdepth))

for arr in arrivaltimes.arrivals:
    if arr.phase == 'SKKKS':
        if arr.puristdist >=180 and arr.puristdist<=360:
            SKKKSarrivalTime=arr.time
    if arr.phase == 'SKKKKS':
        if arr.puristdist >=180 and arr.puristdist<=360:
            SKKKKSarrivalTime=arr.time


templateStart=UTCDateTime(dateTime+timedelta(seconds=(SKKKSarrivalTime-2)))
templateEnd=UTCDateTime(dateTime+timedelta(seconds=(SKKKSarrivalTime+12)))
templateSKKKS=trace1SKKKS.slice(templateStart,templateEnd)


data2=np.loadtxt('FILT_SKKKKS_20260222_1657_0.04_0.2Hz_60samps_Rcomp_TVSBbase_gridnum4_275.4_-94_U6.00_B-90.00_-1amp.xy')
time2=data2[:,0]
amp2=data2[:,2]
trace2Start=dateTime+timedelta(seconds=np.min(time2))
header2={'starttime':trace2Start,'sampling_rate':40.0}
trace2=obspy.Trace(data=amp2,header=header2)

cc=correlate_template(trace2,templateSKKKS,method='fft')
index=np.argmax(cc)
position=index*(1/trace2.stats.sampling_rate)
templatePosition=templateSKKKS.stats.starttime-trace2.stats.starttime
timeshift=position-templatePosition

expTimeShift=SKKKKSarrivalTime-SKKKSarrivalTime

print(f'we must shift trace 1 by {timeshift}s to get trace 2')

templateTime=templateSKKKS.times()+SKKKSarrivalTime-2

fig,(ax1,ax2)=plt.subplots(2,1)
fig.suptitle(f'we must move template {timeshift}s')
ax1.plot(time,amp,c='gray')
ax1.plot(templateTime, templateSKKKS.data, c='pink')
ax2.plot(time2,amp2,c='gray')
ax2.plot(templateTime+timeshift, templateSKKKS.data, c='pink')
fig.text(.5,.02,f'expected prem time shift {expTimeShift}s')
#plt.show()
plt.savefig(f'tight_beamFormed_SKKKS_SKKKKS_crosscorrelate_TVSB', dpi=900, bbox_inches='tight', pad_inches=0.1)