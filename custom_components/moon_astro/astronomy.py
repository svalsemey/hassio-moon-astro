"""Skyfield computations for Moon Astro.

The functions of this module run in the executor. They take the loaded DE440
kernel and a reference time and return the payload fragments published by the
coordinators: angles in degrees, instants as aware UTC datetimes rounded to the
minute, state codes listed in const.
"""

from collections.abc import Iterable
from datetime import UTC, datetime, timedelta, tzinfo
import math
from typing import Any

import numpy as np
from numpy.typing import NDArray
from skyfield import almanac
from skyfield.framelib import ecliptic_frame
from skyfield.jpllib import SpiceKernel
from skyfield.positionlib import ICRF
from skyfield.searchlib import find_maxima, find_minima
from skyfield.timelib import Time
from skyfield.toposlib import GeographicPosition
from skyfield.trigonometry import position_angle_of
from skyfield.units import Angle

from .const import (
    APSIS_EPSILON_DAYS,
    APSIS_SEARCH_DAYS,
    APSIS_STEP_DAYS,
    CULMINATION_EPSILON_DAYS,
    CULMINATION_STEP_DAYS,
    DARK_MOON,
    FIRST_QUARTER,
    FULL_MOON,
    FULL_MOON_NAMES,
    HORIZON_ALTITUDE_DEG,
    KEY_ABOVE_HORIZON,
    KEY_AZIMUTH,
    KEY_DISTANCE,
    KEY_ECLIPTIC_LATITUDE_GEOCENTRIC,
    KEY_ECLIPTIC_LATITUDE_NEXT_FULL_MOON,
    KEY_ECLIPTIC_LATITUDE_NEXT_NEW_MOON,
    KEY_ECLIPTIC_LATITUDE_PREVIOUS_FULL_MOON,
    KEY_ECLIPTIC_LATITUDE_PREVIOUS_NEW_MOON,
    KEY_ECLIPTIC_LATITUDE_TOPOCENTRIC,
    KEY_ECLIPTIC_LONGITUDE_GEOCENTRIC,
    KEY_ECLIPTIC_LONGITUDE_NEXT_FULL_MOON,
    KEY_ECLIPTIC_LONGITUDE_NEXT_NEW_MOON,
    KEY_ECLIPTIC_LONGITUDE_PREVIOUS_FULL_MOON,
    KEY_ECLIPTIC_LONGITUDE_PREVIOUS_NEW_MOON,
    KEY_ECLIPTIC_LONGITUDE_TOPOCENTRIC,
    KEY_ELEVATION,
    KEY_ILLUMINATION,
    KEY_NEXT_APOGEE,
    KEY_NEXT_FIRST_QUARTER,
    KEY_NEXT_FULL_MOON,
    KEY_NEXT_FULL_MOON_ALT_NAMES,
    KEY_NEXT_FULL_MOON_NAME,
    KEY_NEXT_LAST_QUARTER,
    KEY_NEXT_NEW_MOON,
    KEY_NEXT_PERIGEE,
    KEY_NEXT_RISE,
    KEY_NEXT_SET,
    KEY_PARALLAX,
    KEY_PHASE,
    KEY_PREVIOUS_APOGEE,
    KEY_PREVIOUS_FIRST_QUARTER,
    KEY_PREVIOUS_FULL_MOON,
    KEY_PREVIOUS_FULL_MOON_ALT_NAMES,
    KEY_PREVIOUS_FULL_MOON_NAME,
    KEY_PREVIOUS_LAST_QUARTER,
    KEY_PREVIOUS_NEW_MOON,
    KEY_PREVIOUS_PERIGEE,
    KEY_PREVIOUS_RISE,
    KEY_PREVIOUS_SET,
    KEY_TILT,
    KEY_ZODIAC_DEGREE_CURRENT_MOON,
    KEY_ZODIAC_DEGREE_NEXT_FULL_MOON,
    KEY_ZODIAC_DEGREE_NEXT_NEW_MOON,
    KEY_ZODIAC_DEGREE_PREVIOUS_FULL_MOON,
    KEY_ZODIAC_DEGREE_PREVIOUS_NEW_MOON,
    KEY_ZODIAC_SIGN_CURRENT_MOON,
    KEY_ZODIAC_SIGN_NEXT_FULL_MOON,
    KEY_ZODIAC_SIGN_NEXT_NEW_MOON,
    KEY_ZODIAC_SIGN_PREVIOUS_FULL_MOON,
    KEY_ZODIAC_SIGN_PREVIOUS_NEW_MOON,
    LAST_QUARTER,
    PHASE_CODES,
    PHASE_SEARCH_DAYS_AHEAD,
    PHASE_SEARCH_DAYS_BACK,
    PRINCIPAL_PHASE_WINDOW_DEG,
    RISE_SET_EPSILON_DAYS,
    RISE_SET_SEARCH_DAYS,
    ZODIAC_SIGNS,
)

_EARTH_EQUATORIAL_RADIUS_KM = 6378.137

# Payload keys of the (previous, next) instant of each kind of event.
_RISE_KEYS = (KEY_PREVIOUS_RISE, KEY_NEXT_RISE)
_SET_KEYS = (KEY_PREVIOUS_SET, KEY_NEXT_SET)
_PERIGEE_KEYS = (KEY_PREVIOUS_PERIGEE, KEY_NEXT_PERIGEE)
_APOGEE_KEYS = (KEY_PREVIOUS_APOGEE, KEY_NEXT_APOGEE)
_PHASE_KEYS: dict[int, tuple[str, str]] = {
    DARK_MOON: (KEY_PREVIOUS_NEW_MOON, KEY_NEXT_NEW_MOON),
    FIRST_QUARTER: (KEY_PREVIOUS_FIRST_QUARTER, KEY_NEXT_FIRST_QUARTER),
    FULL_MOON: (KEY_PREVIOUS_FULL_MOON, KEY_NEXT_FULL_MOON),
    LAST_QUARTER: (KEY_PREVIOUS_LAST_QUARTER, KEY_NEXT_LAST_QUARTER),
}

# Full moon instant key with its (name, alternative names) keys.
_FULL_MOON_NAME_KEYS: tuple[tuple[str, str, str], ...] = (
    (
        KEY_PREVIOUS_FULL_MOON,
        KEY_PREVIOUS_FULL_MOON_NAME,
        KEY_PREVIOUS_FULL_MOON_ALT_NAMES,
    ),
    (KEY_NEXT_FULL_MOON, KEY_NEXT_FULL_MOON_NAME, KEY_NEXT_FULL_MOON_ALT_NAMES),
)

# Ecliptic (longitude, latitude) and zodiac (sign, degree) keys of each lunation key.
_LUNATION_KEYS: dict[str, tuple[str, str, str, str]] = {
    KEY_PREVIOUS_NEW_MOON: (
        KEY_ECLIPTIC_LONGITUDE_PREVIOUS_NEW_MOON,
        KEY_ECLIPTIC_LATITUDE_PREVIOUS_NEW_MOON,
        KEY_ZODIAC_SIGN_PREVIOUS_NEW_MOON,
        KEY_ZODIAC_DEGREE_PREVIOUS_NEW_MOON,
    ),
    KEY_PREVIOUS_FULL_MOON: (
        KEY_ECLIPTIC_LONGITUDE_PREVIOUS_FULL_MOON,
        KEY_ECLIPTIC_LATITUDE_PREVIOUS_FULL_MOON,
        KEY_ZODIAC_SIGN_PREVIOUS_FULL_MOON,
        KEY_ZODIAC_DEGREE_PREVIOUS_FULL_MOON,
    ),
    KEY_NEXT_NEW_MOON: (
        KEY_ECLIPTIC_LONGITUDE_NEXT_NEW_MOON,
        KEY_ECLIPTIC_LATITUDE_NEXT_NEW_MOON,
        KEY_ZODIAC_SIGN_NEXT_NEW_MOON,
        KEY_ZODIAC_DEGREE_NEXT_NEW_MOON,
    ),
    KEY_NEXT_FULL_MOON: (
        KEY_ECLIPTIC_LONGITUDE_NEXT_FULL_MOON,
        KEY_ECLIPTIC_LATITUDE_NEXT_FULL_MOON,
        KEY_ZODIAC_SIGN_NEXT_FULL_MOON,
        KEY_ZODIAC_DEGREE_NEXT_FULL_MOON,
    ),
}

# -----------------------------------------------------------------------------
# Time helpers
# -----------------------------------------------------------------------------


def round_to_minute_utc(dt: datetime) -> datetime:
    """Round an aware datetime to the nearest minute and express it in UTC.

    Minute alignment keeps timestamp values stable from one refresh to the next.

    Args:
        dt: Aware datetime.

    Returns:
        Aware UTC datetime on a minute boundary.
    """
    utc = dt.astimezone(UTC)
    base = utc.replace(second=0, microsecond=0)
    return base + timedelta(minutes=1) if utc.second >= 30 else base


def _time_to_utc(t: Time | None) -> datetime | None:
    """Return a Skyfield Time as an aware UTC datetime rounded to the minute.

    Args:
        t: Skyfield Time, or None when the event was not found.

    Returns:
        Aware UTC datetime, or None.
    """
    return None if t is None else round_to_minute_utc(t.utc_datetime())


def _surrounding(t_ref: Time, times: Iterable[Time]) -> tuple[Time | None, Time | None]:
    """Return the last event at or before t_ref and the first event after it.

    Args:
        t_ref: Reference time.
        times: Chronological event times.

    Returns:
        A tuple (previous, next); an item is None when no such event exists.
    """
    previous = following = None
    for ti in times:
        if ti.tt > t_ref.tt:
            following = ti
            break
        previous = ti
    return previous, following


# -----------------------------------------------------------------------------
# Positions and coordinates
# -----------------------------------------------------------------------------


def _topocentric_apparent(
    eph: SpiceKernel, t: Time, observer: GeographicPosition
) -> tuple[ICRF, ICRF]:
    """Return the topocentric apparent positions of the Moon and the Sun.

    Args:
        eph: Loaded ephemeris.
        t: Skyfield Time.
        observer: Observer position on the WGS84 ellipsoid.

    Returns:
        A tuple (Moon position, Sun position) seen from the observer.
    """
    site = (eph["earth"] + observer).at(t)
    return site.observe(eph["moon"]).apparent(), site.observe(eph["sun"]).apparent()


def _geocentric_apparent(eph: SpiceKernel, t: Time) -> ICRF:
    """Return the geocentric apparent Moon position.

    Args:
        eph: Loaded ephemeris.
        t: Skyfield Time.

    Returns:
        Apparent position seen from the geocenter.
    """
    return eph["earth"].at(t).observe(eph["moon"]).apparent()


def _ecliptic_lon_lat_deg(position: ICRF) -> tuple[float, float]:
    """Return the coordinates of a position in the true ecliptic of date.

    Skyfield rotates the ICRS vector with its IAU 2006/2000A precession-nutation
    matrix, then by the true obliquity of date.

    Args:
        position: Position carrying its ICRS vector and its time.

    Returns:
        A tuple (longitude in [0, 360), latitude) in degrees.
    """
    lat, lon, _distance = position.frame_latlon(ecliptic_frame)
    return float(lon.degrees) % 360.0, float(lat.degrees)


def _tilt_deg(
    moon_alt_az: tuple[Angle, Angle], sun_alt_az: tuple[Angle, Angle], *, waxing: bool
) -> float:
    """Return the rotation turning a Moon phase image into the Moon seen by the observer.

    The bright limb faces the Sun: its position angle in the horizontal frame,
    counterclockwise from the zenith direction as the observer faces the Moon, is that
    of the Sun relative to the Moon. Phase images draw the line of cusps vertical, with
    the bright limb on the right (270 degrees) while the Moon waxes and on the left
    (90 degrees) while it wanes.

    Args:
        moon_alt_az: Topocentric altitude and azimuth of the Moon.
        sun_alt_az: Topocentric altitude and azimuth of the Sun.
        waxing: True from new moon to full moon.

    Returns:
        Rotation in degrees within [-180, 180), positive clockwise as in the CSS
        rotate() function.
    """
    return float(
        (
            (270.0 if waxing else 90.0)
            - position_angle_of(moon_alt_az, sun_alt_az).degrees
            + 180.0
        )
        % 360.0
        - 180.0
    )


class _GeocentricDistance:
    """Geometric Earth-Moon distance in kilometers as a function of time.

    Instances are the callables expected by the Skyfield extremum searches, which
    read the step_days attribute to size their coarse sampling grid.
    """

    step_days = APSIS_STEP_DAYS

    def __init__(self, eph: SpiceKernel) -> None:
        """Bind the Earth and Moon segments of the ephemeris."""
        self._earth_to_moon = eph["moon"] - eph["earth"]

    def __call__(self, t: Time) -> Any:
        """Return the distance at t; an array when t holds several times."""
        return self._earth_to_moon.at(t).distance().km


class _TopocentricAltitude:
    """Apparent altitude of the Moon center in degrees as a function of time.

    Instances are the callables expected by the Skyfield extremum searches, which
    read the step_days attribute to size their coarse sampling grid.
    """

    step_days = CULMINATION_STEP_DAYS

    def __init__(self, eph: SpiceKernel, observer: GeographicPosition) -> None:
        """Bind the observer site and the Moon segment of the ephemeris."""
        self._site = eph["earth"] + observer
        self._moon = eph["moon"]

    def __call__(self, t: Time) -> Any:
        """Return the altitude at t; an array when t holds several times."""
        # Light deflection shifts the Moon by microarcseconds; skipping it saves time.
        apparent = self._site.at(t).observe(self._moon).apparent(deflectors=())
        return apparent.altaz()[0].degrees


def _horizon_crossings(
    eph: SpiceKernel, observer: GeographicPosition, start: Time, end: Time
) -> tuple[Time, NDArray[np.bool_]]:
    """Return the moonrises and moonsets between two times.

    The altitude is monotonic between consecutive culminations, so each stretch
    between them, or between a culmination and a bound of the range, crosses the
    horizon at most once. Bisecting every stretch whose ends lie on both sides of the
    horizon, then interpolating between the last bounds, finds each crossing at any
    latitude and however briefly the Moon stays above or below the horizon.

    Args:
        eph: Loaded ephemeris.
        observer: Observer position on the WGS84 ellipsoid.
        start: Start of the searched range.
        end: End of the searched range.

    Returns:
        A tuple (chronological crossing times, True for each rise and False for each
        set).
    """
    altitude = _TopocentricAltitude(eph, observer)
    bounds = np.sort(
        np.concatenate(
            (
                (start.tt, end.tt),
                *(
                    search(start, end, altitude, epsilon=CULMINATION_EPSILON_DAYS)[0].tt
                    for search in (find_minima, find_maxima)
                ),
            )
        )
    )
    above = altitude(start.ts.tt_jd(bounds)) > HORIZON_ALTITUDE_DEG
    index = np.flatnonzero(above[:-1] != above[1:])
    rising = ~above[index]
    low, high = bounds[index], bounds[index + 1]
    while np.any(high - low > RISE_SET_EPSILON_DAYS):
        middle = (low + high) / 2.0
        reached = (altitude(start.ts.tt_jd(middle)) > HORIZON_ALTITUDE_DEG) == rising
        low, high = np.where(reached, low, middle), np.where(reached, middle, high)
    ends = altitude(start.ts.tt_jd(np.concatenate((low, high)))).reshape(2, -1)
    fraction = (ends[0] - HORIZON_ALTITUDE_DEG) / (ends[0] - ends[1])
    return start.ts.tt_jd(low + fraction * (high - low)), rising


def _rises_and_sets(
    eph: SpiceKernel, t: Time, observer: GeographicPosition
) -> dict[str, datetime | None]:
    """Return the previous and next moonrises and moonsets.

    The search widens through the half-spans of RISE_SET_SEARCH_DAYS and stops at the
    first one holding the four events, so that it stays short wherever the Moon rises
    and sets every day.

    Args:
        eph: Loaded ephemeris.
        t: Reference time.
        observer: Observer position on the WGS84 ellipsoid.

    Returns:
        The rise and set payload fragment; an instant is None when no such event lies
        within the widest half-span.
    """
    for span in RISE_SET_SEARCH_DAYS:
        crossings, rising = _horizon_crossings(eph, observer, t - span, t + span)
        events = {
            key: _time_to_utc(ti)
            for keys, mask in ((_RISE_KEYS, rising), (_SET_KEYS, ~rising))
            for key, ti in zip(keys, _surrounding(t, crossings[mask]), strict=True)
        }
        if None not in events.values():
            break
    return events


def _moon_parallax_angle_deg(distance_km: float) -> float:
    """Return the equatorial horizontal parallax for a geocentric distance.

    Args:
        distance_km: Geocentric distance to the Moon in kilometers.

    Returns:
        Horizontal parallax in degrees.
    """
    return math.degrees(
        math.asin(
            _EARTH_EQUATORIAL_RADIUS_KM / max(distance_km, _EARTH_EQUATORIAL_RADIUS_KM)
        )
    )


def _round_or_none(value: float | None, ndigits: int) -> float | None:
    """Round a value, passing None through.

    Args:
        value: Value to round, or None.
        ndigits: Number of decimals.

    Returns:
        The rounded value, or None.
    """
    return None if value is None else round(value, ndigits)


# -----------------------------------------------------------------------------
# Phase, zodiac and full moon naming
# -----------------------------------------------------------------------------


def _moon_phase_code(phase_deg: float) -> str:
    """Return the phase code for a Moon phase angle.

    A principal phase (new moon, first quarter, full moon, last quarter) is
    reported while the angle lies within PRINCIPAL_PHASE_WINDOW_DEG of 0, 90, 180
    or 270 degrees; the crescent and gibbous codes cover the rest of each quadrant.

    Args:
        phase_deg: Moon phase angle in degrees, 0 at new moon and 180 at full moon.

    Returns:
        A code listed in PHASE_CODES.
    """
    quadrant, offset = divmod(phase_deg % 360.0, 90.0)
    index = 2 * int(quadrant)
    if offset <= PRINCIPAL_PHASE_WINDOW_DEG:
        return PHASE_CODES[index % 8]
    if offset >= 90.0 - PRINCIPAL_PHASE_WINDOW_DEG:
        return PHASE_CODES[(index + 2) % 8]
    return PHASE_CODES[index + 1]


def _zodiac(lon_deg: float | None, sign_key: str, degree_key: str) -> dict[str, Any]:
    """Return the zodiac sign and the degree within the sign of an ecliptic longitude.

    Args:
        lon_deg: Unrounded ecliptic longitude in [0, 360), or None when unavailable.
        sign_key: Payload key of the sign code.
        degree_key: Payload key of the degree within the sign.

    Returns:
        A payload fragment with both keys, None-valued when the longitude is None.
    """
    if lon_deg is None:
        return {sign_key: None, degree_key: None}
    return {
        sign_key: ZODIAC_SIGNS[int(lon_deg // 30.0) % 12],
        degree_key: round(lon_deg % 30.0, 4),
    }


def _full_moon_name_codes(
    full_moons: Iterable[Time], tz: tzinfo
) -> dict[datetime, str]:
    """Return the name code of each full moon of a chronological sequence.

    A full moon is named after its Gregorian month in the given time zone, or is a
    blue moon when the preceding full moon fell in the same month; the first full
    moon of the sequence can therefore never be recognized as a blue moon.

    Args:
        full_moons: Chronological full moon instants.
        tz: Time zone defining the calendar month boundaries.

    Returns:
        Name codes keyed by the minute-rounded UTC instant published in the payload.
    """
    names: dict[datetime, str] = {}
    previous_month: tuple[int, int] | None = None
    for ti in full_moons:
        utc = ti.utc_datetime()
        local = utc.astimezone(tz)
        month = (local.year, local.month)
        names[round_to_minute_utc(utc)] = (
            "blue_moon" if month == previous_month else FULL_MOON_NAMES[local.month - 1]
        )
        previous_month = month
    return names


def _full_moon_alt_names_state_code(name_code: str | None) -> str | None:
    """Return the translation state code listing the alternative full moon names.

    A blue moon has no traditional alternative names and maps to an empty state.

    Args:
        name_code: Full moon name code.

    Returns:
        Translation state code, or None when no full moon is known.
    """
    if name_code is None:
        return None
    return "" if name_code == "blue_moon" else f"{name_code}_alt_names"


def _snap_to_minute(
    distance: _GeocentricDistance, t: Time, *, is_min: bool
) -> datetime:
    """Return the minute boundary closest to a distance extremum located near t.

    The three minute boundaries around t are compared on the distance itself, so
    the published minute is that of the true extremum whatever the sampling grid of
    the search that produced t.

    Args:
        distance: Geometric Earth-Moon distance function.
        t: Extremum instant located within a few seconds.
        is_min: True for a perigee, False for an apogee.

    Returns:
        Aware UTC datetime on a minute boundary.
    """
    nearest = round_to_minute_utc(t.utc_datetime())
    candidates = [nearest + timedelta(minutes=offset) for offset in (-1, 0, 1)]
    values = distance(t.ts.from_datetimes(candidates))
    return candidates[int(values.argmin() if is_min else values.argmax())]


# -----------------------------------------------------------------------------
# Payloads
# -----------------------------------------------------------------------------


def compute_current_payload(
    eph: SpiceKernel, t: Time, observer: GeographicPosition
) -> dict[str, Any]:
    """Compute the current Moon position.

    Args:
        eph: Loaded ephemeris.
        t: Reference time.
        observer: Observer position on the WGS84 ellipsoid.

    Returns:
        The payload of the main coordinator.
    """
    topocentric, sun = _topocentric_apparent(eph, t, observer)
    alt, az, _distance = topocentric.altaz()
    alt_deg = float(alt.degrees)
    phase_deg = float(almanac.moon_phase(eph, t).degrees)
    geocentric = _geocentric_apparent(eph, t)
    ecl_lon_topo, ecl_lat_topo = _ecliptic_lon_lat_deg(topocentric)
    ecl_lon_geo, ecl_lat_geo = _ecliptic_lon_lat_deg(geocentric)
    distance_km = float(_GeocentricDistance(eph)(t))
    return {
        KEY_PHASE: _moon_phase_code(phase_deg),
        KEY_AZIMUTH: round(float(az.degrees), 4),
        KEY_ELEVATION: round(alt_deg, 4),
        KEY_TILT: round(
            _tilt_deg((alt, az), sun.altaz()[:2], waxing=phase_deg < 180.0), 2
        ),
        KEY_ILLUMINATION: round(
            100.0 * float(geocentric.fraction_illuminated(eph["sun"])), 3
        ),
        KEY_DISTANCE: round(distance_km, 3),
        KEY_PARALLAX: round(_moon_parallax_angle_deg(distance_km), 4),
        KEY_ECLIPTIC_LONGITUDE_TOPOCENTRIC: round(ecl_lon_topo, 6),
        KEY_ECLIPTIC_LATITUDE_TOPOCENTRIC: round(ecl_lat_topo, 6),
        KEY_ECLIPTIC_LONGITUDE_GEOCENTRIC: round(ecl_lon_geo, 6),
        KEY_ECLIPTIC_LATITUDE_GEOCENTRIC: round(ecl_lat_geo, 6),
        KEY_ABOVE_HORIZON: alt_deg > HORIZON_ALTITUDE_DEG,
        **_zodiac(
            ecl_lon_geo, KEY_ZODIAC_SIGN_CURRENT_MOON, KEY_ZODIAC_DEGREE_CURRENT_MOON
        ),
    }


def compute_events_payload(
    eph: SpiceKernel, t: Time, observer: GeographicPosition, tz: tzinfo
) -> dict[str, Any]:
    """Compute the values that only change at astronomical events.

    Args:
        eph: Loaded ephemeris.
        t: Reference time.
        observer: Observer position on the WGS84 ellipsoid.
        tz: Time zone defining the calendar months that name full moons.

    Returns:
        The previous and next moonrises, moonsets, principal phases, full moon names
        and apsides, and the ecliptic and zodiac position of the Moon at the
        surrounding new and full moons.
    """
    times, phases = almanac.find_discrete(
        t - PHASE_SEARCH_DAYS_BACK,
        t + PHASE_SEARCH_DAYS_AHEAD,
        almanac.moon_phases(eph),
    )
    phase_events = list(zip(times, phases, strict=True))
    lunations: dict[str, Time | None] = {}
    for phase, keys in _PHASE_KEYS.items():
        surrounding = _surrounding(t, (ti for ti, p in phase_events if p == phase))
        lunations.update(zip(keys, surrounding, strict=True))
    payload: dict[str, Any] = {key: _time_to_utc(ti) for key, ti in lunations.items()}

    names = _full_moon_name_codes((ti for ti, p in phase_events if p == FULL_MOON), tz)
    for instant_key, name_key, alt_names_key in _FULL_MOON_NAME_KEYS:
        name = names.get(payload[instant_key])
        payload[name_key] = name
        payload[alt_names_key] = _full_moon_alt_names_state_code(name)

    distance = _GeocentricDistance(eph)
    for keys, search, is_min in (
        (_PERIGEE_KEYS, find_minima, True),
        (_APOGEE_KEYS, find_maxima, False),
    ):
        apsides, _distances = search(
            t - APSIS_SEARCH_DAYS,
            t + APSIS_SEARCH_DAYS,
            distance,
            epsilon=APSIS_EPSILON_DAYS,
        )
        payload.update(
            zip(
                keys,
                (
                    None if ti is None else _snap_to_minute(distance, ti, is_min=is_min)
                    for ti in _surrounding(t, apsides)
                ),
                strict=True,
            )
        )

    payload.update(_rises_and_sets(eph, t, observer))

    for instant_key, (lon_key, lat_key, sign_key, degree_key) in _LUNATION_KEYS.items():
        lon, lat = (
            (None, None)
            if (ti := lunations[instant_key]) is None
            else _ecliptic_lon_lat_deg(_geocentric_apparent(eph, ti))
        )
        payload[lon_key] = _round_or_none(lon, 6)
        payload[lat_key] = _round_or_none(lat, 6)
        payload.update(_zodiac(lon, sign_key, degree_key))
    return payload
