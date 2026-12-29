"""Screen route-learning SWRs, align waveforms, and make spectrograms and CSD.

Run with Python, NumPy, SciPy, pandas, h5py and Matplotlib. The original
MATLAB candidate files are read only. See --help for input and output paths.
"""

import argparse
from collections import Counter, defaultdict
from pathlib import Path

import h5py
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, ScalarFormatter
import numpy as np
import pandas as pd
from scipy import fft, ndimage, signal
from scipy.io import savemat


FS = 1000
TIME = np.arange(-200, 201)
LEFT = 'Left_Linear'
RIGHT = 'Right_Linear'
RIGHT_DEPTH_ORDER = [16, 18, 13, 19, 2, 32, 15, 17, 14, 20, 11, 21, 12, 22, 1, 31,
                     9, 23, 10, 24, 7, 25, 4, 30, 8, 26, 5, 27, 6, 28, 3, 29]
PAIR_MS = 75
GROUP_MS = 20
FREQ = np.arange(1, 251)
STFT_TIME = np.arange(-150, 151, 20)
STFT_WINDOW = signal.windows.hamming(100, sym=True)
BASELINE = np.abs(TIME) >= 140
SPW_NEAR = np.abs(TIME) <= 60


def numeric(file, dataset):
    if dataset.attrs.get('MATLAB_empty', 0):
        return np.empty(0)
    return dataset[:]


def field(file, group, name, row):
    reference = group[name][row, 0]
    return numeric(file, file[reference])


def intervals(file, group, name, row):
    return field(file, group, name, row).T.astype(np.int64).reshape(-1, 2) - 1


def robust_sigma(x):
    return max(float(np.median(np.abs(x - np.median(x))) * 1.4826), 1e-8)


def stable_windows(time, gap, kept):
    raw_idx = np.flatnonzero(kept)
    if len(raw_idx) != len(time):
        raise ValueError('EEGLAB kept-sample mask disagrees with saved time vector')
    valid = np.zeros(len(raw_idx), dtype=bool)
    gap_prefix = np.r_[0, np.cumsum(gap, dtype=np.int64)]
    first, last = raw_idx[:-400], raw_idx[400:]
    valid[200:-200] = (last-first == 400) & (gap_prefix[last+1] == gap_prefix[first])
    return valid, raw_idx


def ripple_metrics(voltage, ripple, power, segments, clean):
    starts, ends = segments.T
    peaks = np.array([a + np.argmax(power[a:b+1]) for a,b in segments], dtype=int)
    n = len(peaks)
    measures = {
        'ripple_peak': peaks, 'ripple_power': power[peaks].astype(float),
        'burst_ratio': np.full(n, np.nan), 'spectral_contrast': np.full(n, np.nan),
        'dominant_hz': np.full(n, np.nan), 'narrow_fraction': np.full(n, np.nan),
        'oscillation_cycles': np.zeros(n, dtype=int), 'artifact_crest': np.full(n, np.nan),
        'maximum_abs_lfp': np.full(n, np.nan), 'derivative_sd': np.full(n, np.nan),
        'impulse_power_fraction': np.full(n, np.nan), 'sustained_ripple_ms': np.zeros(n,dtype=int),
        'screen': np.full(n, 'artifact_gap_or_edge', dtype=object),
    }
    if not n:
        return pd.DataFrame(measures)
    selection = np.flatnonzero(clean[peaks])
    if not selection.size:
        return pd.DataFrame(measures)
    selected_peaks = peaks[selection]
    idx = selected_peaks[:,None] + TIME
    # Suppress candidate packets that do not rise above the local ripple baseline.
    outer = np.median(power[idx[:,BASELINE]], axis=1)
    center = np.mean(power[selected_peaks[:,None] + np.arange(-20,21)], axis=1)
    resting_power = np.median(power[::109])
    ratio = center / np.maximum(np.maximum(outer, resting_power), 1e-8)
    smoothed_power = ndimage.uniform_filter1d(power[idx],7,axis=1)
    flank_level = np.quantile(smoothed_power[:,BASELINE],0.9,axis=1)
    threshold = np.maximum(flank_level,1.7*np.maximum(outer,resting_power))
    above = smoothed_power[:,140:261] > threshold[:,None]
    before = np.cumprod(above[:,60::-1],axis=1).sum(axis=1)
    after = np.cumprod(above[:,60:],axis=1).sum(axis=1)
    sustained = np.maximum(before+after-1,0)
    x = voltage[selected_peaks[:,None] + np.arange(-50,50)]
    d = np.abs(np.diff(x,axis=1))
    peak_d = d[:,35:64].max(axis=1)
    crest = peak_d / np.maximum(np.quantile(d,0.90,axis=1),1e-8)
    rate = peak_d / robust_sigma(voltage[1::67]-voltage[:-1:67])
    base = voltage[::109]
    largest = np.max(np.abs(x-np.median(base)),axis=1)
    taper = signal.windows.hann(100, sym=True)
    spectrum = np.abs(fft.rfft(x*taper,n=256,axis=1))**2
    hz = fft.rfftfreq(256,1/FS)
    band = (hz >= 100) & (hz <= 250)
    flank = ((hz >= 42) & (hz <= 94)) | ((hz >= 254) & (hz <= 293))
    dominant = hz[band][spectrum[:,band].argmax(axis=1)]
    contrast = spectrum[:,band].mean(axis=1) / np.maximum(spectrum[:,flank].mean(axis=1),1e-12)
    narrow_fraction = np.sum(spectrum[:,band]*(np.abs(hz[band]-dominant[:,None])<=18),axis=1)
    narrow_fraction /= np.maximum(spectrum[:,band].sum(axis=1),1e-12)
    core_offsets = np.arange(-3,4)
    core = (ripple[selected_peaks[:,None]+core_offsets]**2).sum(axis=1)
    packet = (ripple[selected_peaks[:,None]+np.arange(-30,31)]**2).sum(axis=1)
    core_fraction = core/np.maximum(packet,1e-8)
    cycles = np.zeros(len(selection),dtype=int)
    for j,(i,peak) in enumerate(zip(selection,selected_peaks)):
        first,last = max(starts[i],peak-60), min(ends[i],peak+60)
        maxima = signal.find_peaks(ripple[first:last+1],height=5)[0]
        if maxima.size:
            runs = np.split(maxima, np.flatnonzero(~np.isin(np.diff(maxima),np.arange(3,12)))+1)
            cycles[j] = max(map(len,runs))
    measures['burst_ratio'][selection] = ratio
    measures['spectral_contrast'][selection] = contrast
    measures['dominant_hz'][selection] = dominant
    measures['narrow_fraction'][selection] = narrow_fraction
    measures['oscillation_cycles'][selection] = cycles
    measures['artifact_crest'][selection] = crest
    measures['maximum_abs_lfp'][selection] = largest
    measures['derivative_sd'][selection] = rate
    measures['impulse_power_fraction'][selection] = core_fraction
    measures['sustained_ripple_ms'][selection] = sustained
    artifact = (largest > max(400,18*robust_sigma(base))) | \
        ((rate>8)&(sustained<25)&(((core_fraction>0.50)&(crest>2.35))|((core_fraction>0.40)&(crest>4.5))))
    # Each saved ripple interval already passed four positive peaks >5 units.
    # A three-peak local packet retains brief alternating cycles within that interval.
    good_shape = (cycles>=3)&(ratio>=3.0)&(contrast>=0.90)&(narrow_fraction>=0.28)&(sustained>=20)
    measures['screen'][selection] = np.where(artifact, 'artifact_transient',
                                                np.where(good_shape, 'ripple_pass', 'no_clear_ripple'))
    return pd.DataFrame(measures)


def sharp_waves(trace, segments, clean, row, eid, animal):
    peaks = np.array([a + np.argmax(np.abs(trace[a:b+1])) for a,b in segments],dtype=int)
    kept = clean[peaks]
    peaks,segments = peaks[kept],segments[kept]
    if not peaks.size:
        return np.empty((0,7),dtype=float)
    baseline = np.median(trace[peaks[:,None]+TIME[BASELINE]],axis=1)
    signed = trace[peaks]-baseline
    scale = robust_sigma(trace[::101])
    amplitude = np.abs(signed)
    outer = np.percentile(np.abs(trace[peaks[:,None]+TIME[BASELINE]]-baseline[:,None]),75,axis=1)
    z_threshold = 1.8 if animal=='Leo' else 2.5
    keep = (amplitude>=max(10,z_threshold*scale)) & (amplitude>=1.3*np.maximum(outer,1e-8))
    return np.column_stack((peaks,segments,signed,amplitude/scale,np.full(len(peaks),row),
                            np.full(len(peaks),eid)))[keep]


def local_spw_support(good):
    if not len(good):
        return np.zeros(0,dtype=int)
    return np.array([len(np.unique(good[np.abs(good[:,0]-pk)<=20,5])) for pk in good[:,0]])


def pair_and_group(ripples, waves, animal, session, probe):
    waves = waves[np.argsort(waves[:,0],kind='stable')]
    valid = ripples.index[ripples.screen=='ripple_pass'].to_numpy()
    window = 50
    ripples['spw_peak'] = -1
    ripples['spw_row'] = -1
    ripples['spw_electrode'] = -1
    ripples['spw_signed'] = np.nan
    ripples['spw_robust_sd'] = np.nan
    ripples['spw_contact_support'] = 0
    ripples['event_id'] = ''
    for i,r in zip(valid,ripples.loc[valid].itertuples()):
        a,b = np.searchsorted(waves[:,0],[r.ripple_peak-PAIR_MS,r.ripple_peak+PAIR_MS+1])
        nearby = waves[a:b]
        valid_wave = (nearby[:,1]<=r.end+window)&(nearby[:,2]>=r.start-window)
        if animal == 'Leo':
            valid_wave &= nearby[:,5]==r.row
        good = nearby[valid_wave]
        support = local_spw_support(good) if animal=='Max' else np.ones(len(good),dtype=int)
        allowed = support >= (2 if animal=='Max' else 1)
        if not np.any(allowed):
            ripples.at[i,'screen'] = 'no_clear_spw'
            continue
        good,support = good[allowed],support[allowed]
        strength = good[:,4] - 0.35*np.abs(good[:,0]-r.ripple_peak)/PAIR_MS
        winner = np.argmax(strength)
        w = good[winner]
        ripples.loc[i,['spw_peak','spw_row','spw_electrode','spw_signed','spw_robust_sd','spw_contact_support']] = \
            [int(w[0]),int(w[5]),int(w[6]),w[3],w[4],support[winner]]

    paired = ripples.loc[ripples.screen=='ripple_pass'].sort_values('ripple_peak',kind='stable')
    if paired.empty:
        return []
    centers = paired.ripple_peak.to_numpy()
    p = 0
    winners = []
    while p < len(paired):
        # Use a fixed window from the earliest peak, so chains cannot collapse seconds of activity.
        q = np.searchsorted(centers,centers[p]+GROUP_MS,side='right')
        group = paired.iloc[p:q]
        winner = group.ripple_power.idxmax()
        event_id = f'{animal}_{session}_{probe}_{len(winners)+1:05d}'
        ripples.loc[group.index,'event_id'] = event_id
        ripples.loc[group.index,'screen'] = 'retained_duplicate'
        ripples.at[winner,'screen'] = 'retained_anchor'
        winners.append(winner)
        p = q
    return winners


def link_candidates(original, ripples, original_bounds):
    rows = []
    linked_ids = set()
    for electrode,events in original.groupby('ElectrodeID',sort=False):
        r = ripples[ripples.electrode==electrode]
        starts,ends = r.start.to_numpy(),r.end.to_numpy()
        power,tags,statuses = r.ripple_power.to_numpy(),r.event_id.to_numpy(),r.screen.to_numpy()
        bounds = original_bounds[electrode]
        if len(events)!=len(bounds) or np.any(np.diff(starts)<0) or np.any(np.diff(ends)<0):
            raise ValueError(f'Candidate count or ripple interval order disagrees on electrode {electrode}')
        first = np.searchsorted(ends,bounds[:,0],side='left')
        last = np.searchsorted(starts,bounds[:,1],side='right')
        for index,a,b in zip(events.index,first,last):
            if b<=a:
                rows.append((index,'no_ripple_component','',0))
                continue
            accepted = np.flatnonzero(tags[a:b]!='')+a
            if accepted.size:
                winner = accepted[power[accepted].argmax()]
                ids = set(tags[accepted])
                linked_ids.update(ids)
                rows.append((index,'retained_linked',tags[winner],len(ids)))
            else:
                if 'no_clear_spw' in statuses[a:b]:
                    status = 'no_clear_spw'
                elif 'no_clear_ripple' in statuses[a:b]:
                    status = 'no_clear_ripple'
                else:
                    status = statuses[a+power[a:b].argmax()]
                rows.append((index,status,'',0))
    labels = pd.DataFrame(rows,columns=['row','review_status','retained_event_id','linked_event_count']).set_index('row')
    return original.join(labels).sort_index(), linked_ids


def sg_average(windows):
    starts = np.arange(0,302,20)
    result = np.zeros((len(FREQ),len(starts)))
    for start in range(0,len(windows),64):
        batch = windows[start:start+64]
        frames = batch[:,starts[:,None]+np.arange(100)]*STFT_WINDOW[None,None,:]
        z = fft.rfft(frames,n=1000,axis=-1)[...,1:251]
        result += np.sum(np.abs(z)**2,axis=0).T
    return result * (2/(len(windows)*FS*np.sum(STFT_WINDOW**2)))


def write_qc(path, voltage, ripple, spw, ripples, sample_indices, ids):
    fig, axs = plt.subplots(len(sample_indices),3,figsize=(12,2.0*len(sample_indices)),squeeze=False,
                           sharex=True,layout='constrained')
    for row,idx in enumerate(sample_indices):
        r = ripples.loc[idx]
        center, elec = int(r.ripple_peak), int(r.row)
        win = center+TIME
        j = int(r.spw_row) if r.spw_row>=0 else elec
        for ax, y in zip(axs[row],[voltage[elec],ripple[elec],spw[j]]):
            ax.plot(TIME, y[win],lw=0.9)
            ax.axvline(0,color='#956547',ls='--',lw=0.8)
            ax.set_xlim(-200,200)
        axs[row,0].set_ylabel(f'{r.screen.replace("_"," ")}\n{r.neural_time:.2f} s',fontsize=8)
        for ax,eid in [(axs[row,1],int(r.electrode)),(axs[row,2],ids[j])]:
            ax.text(0.02,0.96,f'ID {eid}',transform=ax.transAxes,fontsize=8,va='top',
                    bbox=dict(facecolor='white',edgecolor='none',alpha=.78,pad=1))
    for ax,name in zip(axs[0], ['Broadband LFP','Ripple band, 100–250 Hz','SPW band, 1–10 Hz']):
        ax.set_title(name,fontsize=10)
    for ax in axs[-1]:
        ax.set_xlabel('Time from ripple-power peak (ms)')
    fig.savefig(path,dpi=155,bbox_inches='tight')
    plt.close(fig)


def process_probe(candidate_file, dest):
    probe = candidate_file.parent.name
    animal,session = candidate_file.parent.parent.name.split('_')
    group_name = f'{animal}_{session}_{probe}'
    print(f'{group_name}: reading recordings',flush=True)
    original = pd.read_csv(candidate_file.with_name('Candidates.csv'))
    with h5py.File(candidate_file) as f:
        g = f['SWR_results']
        n = g['ChannelNum'].size
        time = f['recordingTimeSec'][:].ravel()
        gap = f['audit/GapsAndBufferMask'][:].ravel().astype(bool)
        kept = f['audit/EEGLABKeptSampleMask'][:].ravel().astype(bool)
        clean,_ = stable_windows(time,gap,kept)
        ids = [int(field(f,g,'ChannelNum',j).item()) for j in range(n)]
        def traces(key):
            out = np.empty((n,len(time)),dtype=np.float32)
            for j in range(n):
                out[j] = field(f,g,key,j).ravel()
            return out
        voltage, ripple, spw = traces('voltage'),traces('Bandpass'),traces('SharpWavepass')
        ripple_intervals = [intervals(f,g,'RippleIndices',j) for j in range(n)]
        waves = [intervals(f,g,'SWIndices',j) for j in range(n)]
        original_bounds = {eid:intervals(f,g,'SWR_Ripple_Indices',j) for j,eid in enumerate(ids)}

    power = np.empty_like(ripple)
    records = []
    wave_evidence = []
    for j,eid in enumerate(ids):
        p = np.abs(signal.hilbert(ripple[j],N=fft.next_fast_len(len(time)))[:len(time)])**2
        power[j] = p
        d = ripple_metrics(voltage[j],ripple[j],p,ripple_intervals[j],clean)
        d['row'],d['electrode'] = j,eid
        d['start'],d['end'] = ripple_intervals[j].T
        d['neural_time'] = time[d.ripple_peak.to_numpy(dtype=int)]
        records.append(d)
        wave_evidence.append(sharp_waves(spw[j],waves[j],clean,j,eid,animal))
    ripples = pd.concat(records,ignore_index=True)
    wave_evidence = np.concatenate(wave_evidence)
    winners = pair_and_group(ripples,wave_evidence,animal,session,probe)
    retained = ripples.loc[winners].copy()
    print(f'{group_name}: {len(ripples)} ripple intervals, {len(wave_evidence)} SPW deflections, '
          f'{len(retained)} unique retained, linking original candidates',flush=True)
    reviewed,source_ids = link_candidates(original,ripples,original_bounds)
    # The brush workflow starts from candidates on the same contact. The linear workflow
    # can recover spatially separated components absent from the original candidate CSV.
    if animal == 'Leo':
        retained = retained[retained.event_id.isin(source_ids)].copy()
        inaccessible = (ripples.event_id!='') & ~ripples.event_id.isin(source_ids)
        ripples.loc[inaccessible,'screen'] = 'outside_original_candidate_set'
    retained['linked_original_candidate'] = retained.event_id.isin(source_ids)
    retained['animal'],retained['session'],retained['probe'] = animal,session,probe
    retained['spw_time'] = time[retained.spw_peak.to_numpy(dtype=int)]
    retained['ripple_start_sec'] = time[retained.start.to_numpy(dtype=int)]
    retained['ripple_end_sec'] = time[retained.end.to_numpy(dtype=int)]
    retained['separate_spw_contact'] = retained.electrode!=retained.spw_electrode
    ripples['start_sec'] = time[ripples.start.to_numpy(dtype=int)]
    ripples['end_sec'] = time[ripples.end.to_numpy(dtype=int)]
    reviewed.to_csv(dest/f'{group_name}_original_candidate_review.csv.gz',index=False)
    ripples.to_csv(dest/f'{group_name}_ripple_component_screen.csv.gz',index=False)

    row = retained.row.to_numpy(dtype=int)
    centers = retained.ripple_peak.to_numpy(dtype=int)
    wrap = centers[:,None]+TIME
    ripple_lfp = voltage[row[:,None],wrap]
    ripple_band = ripple[row[:,None],wrap]
    ripple_power = power[row[:,None],wrap]
    signed_spw = spw[retained.spw_row.to_numpy(dtype=int)[:,None],wrap]
    signed_spw = signed_spw-np.median(signed_spw[:,BASELINE],axis=1)[:,None]
    negative_spw = -signed_spw*np.sign(retained.spw_signed.to_numpy())[:,None]
    secondary_data = {}
    if animal=='Max' and len(retained):
        ids_arr = np.asarray(ids)
        # Export all contact-space averages. A spatial derivative is calculated only
        # when a mapped geometry is supplied. No interpolated missing contacts.
        stacks = np.empty((len(ids),len(TIME)))
        rp_stacks = np.empty_like(stacks)
        signed_event_values = []
        spw_peaks = retained.spw_peak.to_numpy(dtype=int)
        for j in range(len(ids)):
            w = spw[j,wrap]
            w = w-np.median(w[:,BASELINE],axis=1)[:,None]
            stacks[j] = w.mean(axis=0)
            rp_stacks[j] = power[j,wrap].mean(axis=0)
            signed_event_values.append(spw[j,spw_peaks]-np.median(spw[j,wrap[:,BASELINE]],axis=1))
        secondary_data = dict(electrode_ids=ids_arr, mean_spw=stacks,
                              mean_ripple_power=rp_stacks, spw_peak_profile=np.array(signed_event_values))

    samples = []
    for kind in ('retained_anchor','artifact_transient','no_clear_ripple','no_clear_spw'):
        choices = ripples[(ripples.screen==kind)&clean[ripples.ripple_peak.to_numpy(dtype=int)]]
        if len(choices):
            ranked = choices.sort_values('ripple_power')
            samples.extend(ranked.iloc[[len(ranked)//2,int((len(ranked)-1)*0.9)]].index.unique().tolist())
    if samples:
        write_qc(dest/f'{group_name}_review_examples.png',voltage,ripple,spw,ripples,samples,ids)
    summary = dict(animal=animal,session=session,probe=probe,original_candidate_rows=len(original),
                   ripple_intervals=len(ripples), strong_spw_intervals=len(wave_evidence),
                   retained_events=len(retained), recovered_without_original_link=int((~retained.linked_original_candidate).sum()),
                   cross_contact_retained=int(retained.separate_spw_contact.sum()))
    summary.update({f'original_{key}':val for key,val in Counter(reviewed.review_status).items()})
    summary.update({f'ripple_{key}':val for key,val in Counter(ripples.screen).items()})
    retained.to_csv(dest/f'{group_name}_retained_events.csv',index=False)
    return retained,dict(lfp=ripple_lfp, ripple_band=ripple_band, power=ripple_power,
                         spw=signed_spw, oriented_spw=negative_spw),secondary_data,summary


def pooled_selections(table):
    chosen = []
    for _, events in table.groupby(['animal','session'],sort=False):
        if len(events)==0:
            continue
        # Pair bilateral events one-to-one in neural-clock time. Unilateral
        # events remain independent even when close together on the same side.
        if events.animal.iloc[0]=='Leo':
            chosen += events.index.tolist()
            continue
        right = events[events.probe==RIGHT].sort_values('neural_time')
        left = events[events.probe==LEFT].sort_values('neural_time')
        left_t = left.neural_time.to_numpy()
        left_ids = left.index.to_numpy()
        used = set()
        for i,r in right.iterrows():
            first,last = np.searchsorted(left_t,[r.neural_time-GROUP_MS/FS,r.neural_time+GROUP_MS/FS])
            near = [k for k in range(first,last) if left_ids[k] not in used]
            if not near:
                chosen.append(i)
                continue
            j = left_ids[min(near,key=lambda k:abs(left_t[k]-r.neural_time))]
            used.add(j)
            chosen.append(i if r.ripple_power>=table.at[j,'ripple_power'] else j)
        chosen += [i for i in left_ids if i not in used]
    return np.asarray(chosen,dtype=int)


def plot_summary(dest, name, windows):
    n = len(windows['lfp'])
    if n==0:
        return None
    mean = {k:v.mean(axis=0) for k,v in windows.items()}
    ps = sg_average(windows['lfp'])
    smoothed = ndimage.gaussian_filter(ps,1,mode='nearest')
    log_hz = np.geomspace(1,250,250)
    display = np.column_stack([np.interp(log_hz,FREQ,col) for col in smoothed.T])
    db = 10*np.log10(np.maximum(display,1e-20))
    fig, axs = plt.subplots(3,1,figsize=(8,7.2),sharex=True,layout='constrained')
    for key, ax, title, color in zip(
            ['lfp','power','spw'],axs,['Broadband LFP on ripple anchor','Ripple power, 100–250 Hz','SPW on selected contact, 1–10 Hz'],
            ['#183e64','#934b1c','#21695a']):
        ax.plot(TIME,mean[key],color=color,lw=1.8)
        ax.axvline(0,color='0.35',ls='--',lw=0.8)
        ax.set_title(title,loc='left',fontsize=11)
        ax.set_ylabel('a.u.²' if key=='power' else 'a.u.')
        ax.spines[['top','right']].set_visible(False)
    axs[2].plot(TIME,mean['oriented_spw'],color='#512b75',lw=1.4,ls='--',label='Negative-oriented SPW')
    axs[2].legend(['Signed SPW','Ripple peak','Negative-oriented SPW'],frameon=False,fontsize=8,loc='lower right')
    axs[-1].set_xlabel('Time from maximum ripple power (ms)')
    axs[-1].set_xlim(-200,200)
    fig.suptitle(f'{name.replace("_"," ")}  ·  {n:,} retained events',fontsize=13)
    fig.savefig(dest/f'{name}_mean_waveforms.png',dpi=215)
    plt.close(fig)

    fig = plt.figure(figsize=(12,6),layout='constrained')
    layout = fig.add_gridspec(2,2,width_ratios=[1.15,1])
    for ax, (low,high,ticks) in zip([fig.add_subplot(layout[:,0]),fig.add_subplot(layout[0,1]),fig.add_subplot(layout[1,1])],
                 [(1,250,[1,10,30,100,250]),(100,250,[100,150,200,250]),(1,30,[1,5,10,20,30])]):
        band = (log_hz>=low)&(log_hz<=high)
        mn,mx = np.percentile(db[band],[3,99.5])
        im = ax.pcolormesh(STFT_TIME,log_hz,db,shading='nearest',cmap='magma',vmin=mn,vmax=mx)
        ax.set(yscale='log',ylim=(low,high),xlim=(-200,200),title=f'{low}–{high} Hz',ylabel='Frequency (Hz)')
        ax.yaxis.set_major_locator(FixedLocator(ticks))
        ax.yaxis.set_major_formatter(ScalarFormatter())
        ax.yaxis.set_minor_locator(plt.NullLocator())
        ax.axvline(0,color='white',lw=0.8,ls='--',alpha=0.75)
        fig.colorbar(im,ax=ax,label='PSD (dB re 1 a.u.²/Hz)')
        ax.set_xlabel('Time from maximum ripple power (ms)')
    fig.suptitle(f'{name.replace("_"," ")}  ·  {n:,} retained events',fontsize=14)
    fig.savefig(dest/f'{name}_spectrograms.png',dpi=215)
    plt.close(fig)
    savemat(dest/f'{name}_averages.mat',dict(time_ms=TIME, stft_center_ms=STFT_TIME,
            frequency_hz=FREQ,psd_linear=ps, n_events=n, **{f'mean_{k}':v for k,v in mean.items()}),do_compression=True)
    pd.DataFrame(dict(time_ms=TIME,**mean)).to_csv(dest/f'{name}_mean_traces.csv',index=False)
    return n


def plot_laminar(dest,name,stacks,depth_order=None,geometry='unmapped'):
    ids = stacks['electrode_ids']
    lfp = stacks['mean_spw']
    ripple = stacks['mean_ripple_power']
    absolute = stacks['spw_peak_profile']
    if depth_order is not None:
        order = [int(np.flatnonzero(ids==eid).item()) for eid in depth_order]
        ids,lfp,ripple,absolute = ids[order],lfp[order],ripple[order],absolute[order]
    axis = np.arange(len(ids))*100 if depth_order is not None else ids
    has_csd = depth_order is not None
    if has_csd:
        # Standard three-contact 1-D spatial second difference.
        # Convert the archived scale (0.25 of microvolts) to V before taking derivatives.
        csd = -0.3*np.diff(lfp*4e-6,n=2,axis=0)/(100e-6)**2
    fig, axs = plt.subplots(1,3 if has_csd else 2,figsize=(12 if has_csd else 8.5,5),layout='constrained')
    for a,z,y,title,cm,signed,label in zip(axs,
            [lfp,ripple,csd if has_csd else None],[axis,axis,axis[1:-1]],
            ['Signed SPW LFP','Ripple power','SPW-band CSD'],['RdBu_r','magma','RdBu_r'],
            [True,False,True],['a.u.','a.u.²','A/m³']):
        vmax = max(np.percentile(np.abs(z),99),1e-10)
        im = a.pcolormesh(TIME,y,z,cmap=cm,shading='nearest',vmin=-vmax if signed else 0,vmax=vmax)
        fig.colorbar(im,ax=a,label=label)
        a.axvline(0,color='.25' if signed else 'white',ls='--',lw=0.8)
        a.invert_yaxis()
        a.set(title=title,xlabel='Time from ripple maximum (ms)',
              ylabel='Relative depth (µm)' if has_csd else 'Electrode ID')
    subtitle = f'  ·  {geometry}' if has_csd else ''
    fig.suptitle(f'{name.replace("_"," ")}  ·  {absolute.shape[1]:,} retained events{subtitle}',fontsize=13)
    fig.savefig(dest/f'{name}_laminar.png',dpi=215)
    plt.close(fig)
    signed_profile = lfp[:,SPW_NEAR]
    latency = int(TIME[SPW_NEAR][np.argmax(np.max(np.abs(signed_profile),axis=0))])
    trough,peak = lfp[:,latency+200].min(),lfp[:,latency+200].max()
    val = dict(electrode_ids=ids,time_ms=TIME,y_axis=axis,mean_spw=lfp,mean_ripple_power=ripple,
               n_events=absolute.shape[1],peak_window_latency_ms=latency,
               peak_window_min=trough,peak_window_max=peak)
    if has_csd:
        val.update(csd_a_m3=csd,csd_depth_um=axis[1:-1])
    savemat(dest/f'{name}_laminar.mat',val,do_compression=True)
    print(f'{name}: SPW profile at {latency:+} ms: min {trough:.2f}, max {peak:.2f} (archived a.u.)',flush=True)
    opposite = (absolute.min(axis=0)<=-10)&(absolute.max(axis=0)>=10)
    if has_csd:
        crossings = np.flatnonzero(np.signbit(lfp[:-1,latency+200])!=np.signbit(lfp[1:,latency+200]))
        intervals = ', '.join(f'{axis[i]}–{axis[i+1]}' for i in crossings)
    else:
        intervals = ''
    return dict(group=name,n_events=absolute.shape[1],csd_geometry=geometry,
                both_polarities_fraction=opposite.mean(),mean_zero_crossing_depth_intervals_um=intervals,
                strongest_spw_latency_ms=latency,min_spw_across_contacts=trough,max_spw_across_contacts=peak)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,default=Path(__file__).resolve().parent / 'route_results')
    p.add_argument('--output',type=Path,default=None)
    p.add_argument('--left-depth-ids',nargs=32,type=int,metavar='ID',help='Verified superficial-to-deep electrode IDs for the left probe')
    p.add_argument('--provisional-left-map',action='store_true',help='Use the right map +64 for exploratory left CSD')
    opts = p.parse_args()
    dest = opts.output or opts.input/'Waveform_Review'
    dest.mkdir(parents=True,exist_ok=True)
    files = sorted(opts.input.glob('*/*/SWR_results_preusercheck.mat'))
    if len(files)!=6:
        raise RuntimeError(f'Expected all six completed input probe groups, found {len(files)}')
    if opts.left_depth_ids is not None and set(opts.left_depth_ids)!=set(range(65,97)):
        p.error('--left-depth-ids must contain each of 65–96 once')
    left = opts.left_depth_ids
    left_geometry = 'supplied left map' if left is not None else 'unmapped'
    if left is None and opts.provisional_left_map:
        left = [i+64 for i in RIGHT_DEPTH_ORDER]
        left_geometry = 'provisional left map'

    def geometry(side,session):
        if side==RIGHT:
            return RIGHT_DEPTH_ORDER, 'documented right map' if session=='260507' else 'right map carried across sessions'
        return left,left_geometry
    all_events, all_windows, summaries, laminar = [], [], [], []
    linear = defaultdict(list)
    for f in files:
        events,windows,spatial,summary = process_probe(f,dest)
        all_events.append(events); all_windows.append(windows); summaries.append(summary)
        name = f'{summary["animal"]}_{summary["session"]}_{summary["probe"]}'
        if spatial:
            side = summary['probe']
            depth_order,status = geometry(side,summary['session'])
            laminar.append(plot_laminar(dest,name,spatial,depth_order,status))
            linear[side].append(spatial)
    table = pd.concat(all_events,ignore_index=True)
    windows = {key:np.concatenate([x[key] for x in all_windows]) for key in all_windows[0]}
    chosen = pooled_selections(table)
    table['included_in_animal_average'] = False
    table.loc[chosen,'included_in_animal_average'] = True
    table.to_csv(dest/'Retained_SWR_events.csv',index=False)
    pd.DataFrame(summaries).fillna(0).to_csv(dest/'Review_summary.csv',index=False)
    for animal in ('Leo','Max'):
        group = chosen[table.animal.to_numpy()[chosen]==animal]
        print(f'{animal}: using {len(group)} unique events for animal average',flush=True)
        plot_summary(dest,animal,{k:v[group] for k,v in windows.items()})
    for side,batches in linear.items():
        weights = [b['spw_peak_profile'].shape[1] for b in batches]
        pooled = dict(electrode_ids=batches[0]['electrode_ids'],
                      mean_spw=np.average([b['mean_spw'] for b in batches],axis=0,weights=weights),
                      mean_ripple_power=np.average([b['mean_ripple_power'] for b in batches],axis=0,weights=weights),
                      spw_peak_profile=np.concatenate([b['spw_peak_profile'] for b in batches],axis=1))
        depth_order,status = geometry(side,None)
        laminar.append(plot_laminar(dest,'Max_'+side,pooled,depth_order,status))
        select = np.flatnonzero(table.probe.to_numpy()==side)
        plot_summary(dest,'Max_'+side,{k:v[select] for k,v in windows.items()})
    pd.DataFrame(laminar).to_csv(dest/'Laminar_summary.csv',index=False)
    print(f'Finished. Outputs saved to {dest}',flush=True)


if __name__=='__main__':
    main()
