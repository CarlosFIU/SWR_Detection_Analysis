"""Export the retained route-learning events in the lab's MATLAB timing schema."""

from argparse import ArgumentParser
from pathlib import Path

import h5py
import numpy as np
import pandas as pd


DEFAULT_ROOT = Path(__file__).resolve().parent / 'route_results'


def read_field(file, group, field, row):
    data = file[group[field][row, 0]]
    if data.attrs.get('MATLAB_empty', 0):
        return np.empty(tuple(data[:]), dtype=float)
    return data[:].T


def numeric_dataset(parent, name, value):
    value = np.asarray(value, dtype='<f8')
    if value.size:
        compression = {'compression': 'gzip', 'shuffle': True} if value.size > 1024 else {}
        dataset = parent.create_dataset(name, data=value.T, **compression)
    else:
        dataset = parent.create_dataset(name, data=np.asarray(value.shape, dtype='<u8'))
        dataset.attrs['MATLAB_empty'] = np.uint8(1)
    dataset.attrs['MATLAB_class'] = np.bytes_('double')
    if parent.name == '/#refs#':
        dataset.attrs['H5PATH'] = np.bytes_(dataset.name)
    return dataset


def collect_channels(file, events):
    source = file['SWR_results']
    n = source['ChannelNum'].size
    channel_ids = [int(read_field(file, source, 'ChannelNum', row).item()) for row in range(n)]
    clock = read_field(file, source, 'time', 0)
    time = clock.ravel()
    np.testing.assert_array_equal(time, file['recordingTimeSec'][:].ravel() * 1000)
    raw_samples = np.flatnonzero(file['audit/EEGLABKeptSampleMask'][:].ravel())
    gaps = file['audit/GapsAndBufferMask'][:].ravel()
    gap_prefix = np.r_[0, np.cumsum(gaps, dtype=np.int64)]
    ripples = [read_field(file, source, 'RippleIndices', row) for row in range(n)]
    waves = [read_field(file, source, 'SWIndices', row) for row in range(n)]
    spw_bounds = {}
    ordered = events.sort_values('ripple_peak')
    for spw_row, paired in ordered.groupby('spw_row'):
        spw = read_field(file, source, 'SharpWavepass', spw_row).ravel()
        bounds = waves[spw_row].astype(int)
        for event in paired.itertuples():
            assert event.spw_electrode == channel_ids[spw_row]
            peak = event.spw_peak + 1
            matches = [
                (a, b) for a, b in bounds[(bounds[:, 0] <= peak) & (peak <= bounds[:, 1])]
                if a + np.argmax(np.abs(spw[a - 1:b])) == peak
            ]
            if len(matches) != 1:
                raise ValueError(f'{event.event_id}: expected one matching SPW interval, got {matches}')
            spw_bounds[event.event_id] = matches[0]

    channels = []
    for row, electrode in enumerate(channel_ids):
        selected = ordered[ordered.row == row]
        assert (selected.electrode == electrode).all()
        ripple = selected[['start', 'end']].to_numpy(dtype=int) + 1
        spw = np.array([spw_bounds[key] for key in selected.event_id], dtype=int).reshape(-1, 2)
        ripple_peaks = selected.ripple_peak.to_numpy(dtype=int) + 1
        spw_peaks = selected.spw_peak.to_numpy(dtype=int) + 1
        assert set(map(tuple, ripple)).issubset(set(map(tuple, ripples[row])))
        assert np.all((ripple[:, 0] <= ripple_peaks) & (ripple_peaks <= ripple[:, 1]))
        np.testing.assert_allclose(time[ripple - 1] / 1000,
                                   selected[['ripple_start_sec', 'ripple_end_sec']].to_numpy(),
                                   rtol=0, atol=1e-9)
        np.testing.assert_allclose(time[ripple_peaks - 1] / 1000, selected.neural_time,
                                   rtol=0, atol=1e-9)
        np.testing.assert_allclose(time[spw_peaks - 1] / 1000, selected.spw_time,
                                   rtol=0, atol=1e-9)
        extent = np.column_stack((np.minimum(ripple[:, 0], spw[:, 0]),
                                  np.maximum(ripple[:, 1], spw[:, 1])))
        first, last = raw_samples[extent - 1].T
        crosses_gap = ((last - first != extent[:, 1] - extent[:, 0]) |
                       (gap_prefix[last + 1] != gap_prefix[first]))
        channels.append(dict(
            ChannelNum=[[electrode]], Samplingrate=read_field(file, source, 'Samplingrate', row),
            NSxRow=read_field(file, source, 'NSxRow', row), time=clock,
            RippleIndices=ripples[row], SWIndices=waves[row], Indices=extent,
            SWR_Ripple_Indices=ripple, SWR_SW_Indices=spw, Ripplecenters=ripple_peaks[None, :],
            SWcenters=spw_peaks[None, :], SWR_SW_ChannelNum=selected.spw_electrode.to_numpy()[:, None],
            SWR_Times=time[extent - 1], SWR_Ripple_Times=time[ripple - 1],
            SWR_SW_Times=time[spw - 1], RipplePeakTime=time[ripple_peaks - 1, None],
            SWPeakTime=time[spw_peaks - 1, None],
            IncludedInAnimalAverage=selected.included_in_animal_average.to_numpy()[:, None],
            FullSpanCrossesGapOrCut=crosses_gap[:, None],
        ))
    assert sum(len(channel['Indices']) for channel in channels) == len(events)
    return channels


def write_timing_mat(source_path, path, events):
    with h5py.File(source_path, 'r') as source, source_path.open('rb') as stream:
        channels = collect_channels(source, events)
        header = stream.read(128)  # Native MATLAB v7.3 header, including the HDF5 schema version.
    staging = path.with_suffix('.tmp')
    with h5py.File(staging, 'w', userblock_size=512) as file:
        group = file.create_group('SWR_results')
        refs = file.create_group('#refs#')
        fields = list(channels[0])
        group.attrs['MATLAB_class'] = np.bytes_('struct')
        field_type = h5py.vlen_dtype(np.dtype('S1'))
        labels = np.empty(len(fields), dtype=object)
        for i, field in enumerate(fields):
            labels[i] = np.frombuffer(field.encode('ascii'), dtype='S1')
        group.attrs.create('MATLAB_fields', labels, dtype=field_type)
        clock = numeric_dataset(refs, 'time', channels[0]['time'])
        for field in fields:
            entries = group.create_dataset(field, (len(channels), 1), dtype=h5py.ref_dtype)
            for row, channel in enumerate(channels):
                dataset = clock if field == 'time' else numeric_dataset(refs, f'{field}_{row}', channel[field])
                entries[row, 0] = dataset.ref
    with staging.open('r+b') as stream:
        stream.write(header)
    staging.replace(path)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('destination', type=Path)
    parser.add_argument('--root', type=Path, default=DEFAULT_ROOT)
    args = parser.parse_args()
    args.destination.mkdir(parents=True, exist_ok=True)
    review = args.root / 'Waveform_Review' / 'Retained_SWR_events.csv'
    retained = pd.read_csv(review, dtype={'session': str})
    for (animal, session, probe), events in retained.groupby(['animal', 'session', 'probe']):
        tag = f'{animal}_{session}'
        source = args.root / tag / probe / 'SWR_results_preusercheck.mat'
        path = args.destination / f'{tag}_{probe}_SWR_results_processed.mat'
        write_timing_mat(source, path, events)
        print(f'{path.name}: {len(events)} retained probe events', flush=True)


if __name__ == '__main__':
    main()
