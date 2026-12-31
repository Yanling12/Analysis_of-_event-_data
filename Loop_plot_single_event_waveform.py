# %%
import obspy 
from obspy.core.inventory import Inventory, Network, Station, Channel, Site
from obspy import read, read_inventory
from obspy import UTCDateTime
from obspy.signal.filter import bandpass
from obspy.geodetics import locations2degrees
from obspy.geodetics import degrees2kilometers
import numpy as np
import scipy
from glob import glob
import matplotlib.pyplot as plt
from obspy.signal.tf_misfit import plot_tfr
import os

# %%
file='regional_event_lst'
origin_time_list=[]
with open(file) as f:
    for line in f.readlines():
        #print(line)
        time=line.split(' ')[0]
        eve_lat=line.split(' ')[1]
        eve_lon=line.split(' ')[2]
        origin_time_list.append([time,eve_lat,eve_lon])

for i_, event_inf in enumerate(origin_time_list):
    event_t=event_inf[0]
    event_lat=event_inf[1]
    event_lon=event_inf[2]
    #print(event_t)
    file_path='/home/yanling/Downloads/Event_data/events_waveform_xml/'+event_t+'/'
    files=glob(file_path+'waveforms/'+'*.mseed')

    for i, file in enumerate(files):
        #print(file)
        sta_nam=file.split('/')[8].split('..')[0]
        xml=file_path+'stations/'+sta_nam+'.xml'
        inv = read_inventory(xml)
        
        sta_lat=inv[0][0].latitude
        sta_lon=inv[0][0].longitude
        degress=locations2degrees(sta_lat, sta_lon,float(event_lat), float(event_lon))
        distance=degrees2kilometers(degress)
        traveltime1=distance/4+2*60
        traveltime2=distance/2+2*60
        distance_array=np.array([1,-1])

        fig = plt.figure(figsize=(12,6))

        #freqmin=1/125
        #freqmax=1/5
        freqmin=1/150
        freqmax=1/5
        o_time=event_t
        st=read(file)
        tr = st[0].copy()
        origin_time=obspy.UTCDateTime(o_time)
        # desample
        tr.resample(1.0)
        # remove_response
        tr.remove_response(inventory=inv) 

        #print(tr)
        tr.trim(origin_time - 2*60 , origin_time + 20 * 60)
        #print(tr)
        # remove mean and trend 
        tr.data = scipy.signal.detrend(tr.data,type='linear')
        tr.data = scipy.signal.detrend(tr.data,type='constant')
        # taper and filter
        tr.taper(max_percentage=0.05,type='hann')
        tr.data=bandpass(tr.data,freqmin,freqmax,1, corners=4,zerophase=True)
        tr.taper(max_percentage=0.05,type='hann')

        plt.plot(tr.data/tr.data.max()) 
        plt.plot([traveltime1,traveltime1],distance_array,'r--', linewidth=2)
        plt.plot([traveltime2,traveltime2],distance_array,'g--', linewidth=2)
        plt.title(o_time+'_'+sta_nam+'.HHZ'+'_'+str(round(freqmin,3))+'Hz-'+str(freqmax)+'Hz')
        plt.xlabel('Time(s)')
        plt.savefig(file_path+'waveforms/'+o_time+'_'+sta_nam+'.png')
        print(o_time+'_'+sta_nam+'.png')

# %%
