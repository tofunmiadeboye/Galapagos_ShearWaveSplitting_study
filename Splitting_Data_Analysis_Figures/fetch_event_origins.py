# fetch_event_origins.py
#Looks up the origin time and depth of every candidate event of one station in the USGS ComCat catalog and saves them to input/event_origins_<STATION>.csv.
# The SAC headers give the event location and magnitude but not its origin time, which is needed to predict the SKS and S arrival times. 
# This is the only step that needs an internet connection; 
# The plotting scripts read the saved table. 
# The table is already provided, so this script only has to be run again if waveforms are added.
# Each waveform is matched to the largest M >= 5 catalog event within 200 km of the header location and within 12 hours of the start of the trace.
#Run: python3 fetch_event_origins.py [STATION]   e.g. python3 fetch_event_origins.py G41

import argparse
import csv
import json
import urllib.request

from obspy import UTCDateTime, read

import sks_snr_band as sb

STATION = 'G31'
CHANNEL = 'HH1'        # any one component; the event list is the same for all

SEARCH_RADIUS_KM = 200
SEARCH_HALF_WINDOW_SEC = 43200
SEARCH_MIN_MAGNITUDE = 5.0


def query_usgs(trace):
    sac = trace.stats.sac
    t0 = trace.stats.starttime - SEARCH_HALF_WINDOW_SEC
    t1 = trace.stats.starttime + SEARCH_HALF_WINDOW_SEC
    url = ('https://earthquake.usgs.gov/fdsnws/event/1/query'
           f'?format=geojson&starttime={str(t0)[:19]}&endtime={str(t1)[:19]}'
           f'&minmagnitude={SEARCH_MIN_MAGNITUDE}&latitude={sac.evla}&longitude={sac.evlo}'
           f'&maxradiuskm={SEARCH_RADIUS_KM}&orderby=magnitude')
    with urllib.request.urlopen(url, timeout=30) as r:
        features = json.loads(r.read())['features']
    return features[0] if features else None


def main():
    global STATION
    parser = argparse.ArgumentParser(description='Fetch USGS origin times for the candidate events of one station.')
    parser.add_argument('station', nargs='?', default=STATION, help=f'station code (default {STATION})')
    STATION = parser.parse_args().station
    rows = []
    for event in sb.list_events(STATION, CHANNEL):
        trace = read(str(sb.waveform_path(STATION, event, CHANNEL)))[0]
        if not sb.is_candidate(trace):
            continue
        try:
            match = query_usgs(trace)
        except Exception as e:
            print(f'  {event}: query failed ({e})')
            continue
        if match is None:
            print(f'  {event}: no catalog event found')
            continue
        origin = UTCDateTime(match['properties']['time'] / 1000.0)
        rows.append(dict(event=event,
                         origin_time=origin.isoformat(),
                         depth_km=match['geometry']['coordinates'][2],
                         magnitude=match['properties']['mag'],
                         usgs_id=match['id']))

    out = sb.origins_file(STATION)
    with open(out, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=['event', 'origin_time', 'depth_km', 'magnitude', 'usgs_id'])
        writer.writeheader()
        writer.writerows(rows)
    print(f'{STATION}: saved origins of {len(rows)} events to {out}')


if __name__ == '__main__':
    main()
