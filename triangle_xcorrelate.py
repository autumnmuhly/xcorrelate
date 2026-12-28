import obspy
from obspy.signal.cross_correlation import correlate_template
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import hilbert
from getPhases import calcSKSSlow
from obspy.io.sac.sactrace import SACTrace

st1=obspy.read('triangle.sac')
sac1=SACTrace.from_obspy_trace(st1[0])
origintime=sac1.reftime+0

st2=obspy.read('padded_triangle.sac')

template=st1[0].slice(origintime+20,origintime+80)

cc=correlate_template(st2[0],template,method='fft')
index=np.argmax(cc)
position=index*(1/st2[0].stats.sampling_rate)
templatePosition=template.stats.starttime-st2[0].stats.starttime
timeshift=position-templatePosition

print(f'this is the time shift {timeshift}')

fig,(ax1,ax2)=plt.subplots(2,1)
fig.suptitle(f'we must move template {timeshift}s')
ax1.plot(st1[0].times(), st1[0].data, c='gray')
ax1.plot(template.times(reftime=origintime), template.data, c='pink')
ax2.plot(st2[0].times(),st2[0].data,'gray')
ax2.plot(template.times(reftime=origintime)+timeshift, template.data, c='pink')
# ax2.plot(templateSKS.times(reftime=origintime)+timeshift, templateSKS.data, c='pink')
plt.savefig(f'simpleTriangle_xcorrelate.png', dpi=900, bbox_inches='tight', pad_inches=0.1)
plt.show()