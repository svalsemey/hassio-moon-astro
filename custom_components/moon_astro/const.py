"""Constants for the Moon Astro integration.

This module centralizes stable keys used by the coordinator and entities.
Keys must remain stable over time to avoid entity_id churn in Home Assistant.
"""

# Domain and basic config
DOMAIN = "moon_astro"
MANUFACTURER = "Moon Astro"
MODEL = "Skyfield DE440"
NAME = "Moon Astro"
DEFAULT_SCAN_INTERVAL = 300  # seconds
DEFAULT_USE_HA_TZ = True
DEFAULT_EVENTS_REFRESH_FALLBACK = 86400  # seconds (24h)
CONF_SCAN_INTERVAL = "scan_interval"
CONF_LAT = "latitude"
CONF_LON = "longitude"
CONF_ALT = "elevation"
CONF_USE_HA_TZ = "use_ha_timezone"
CONF_TIME_ZONE = "time_zone"
CONF_EVENTS_REFRESH_FALLBACK = "events_refresh_fallback"

# Files and external resources
CACHE_DIR_NAME = ".skyfield"
DE440_FILE = "de440.bsp"
DE440_URL = "https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440.bsp"
# A complete DE440 kernel weighs about 115 MB; anything smaller is a truncated copy
MIN_EPHEMERIS_SIZE_BYTES = 100 * 1024 * 1024

# Moon phase codes from Skyfield almanac (integers)
DARK_MOON = 0
FIRST_QUARTER = 1
FULL_MOON = 2
LAST_QUARTER = 3

# Data keys exposed by the coordinator
KEY_PHASE = "phase"
KEY_AZIMUTH = "azimuth"
KEY_ELEVATION = "elevation"
KEY_ILLUMINATION = "illumination"
KEY_DISTANCE = "distance"
KEY_PARALLAX = "parallax"
KEY_TILT = "tilt"

# Topocentric ecliptic coordinates (apparent, ecliptic of date)
KEY_ECLIPTIC_LONGITUDE_TOPOCENTRIC = "ecliptic_longitude_topocentric"
KEY_ECLIPTIC_LATITUDE_TOPOCENTRIC = "ecliptic_latitude_topocentric"

# Geocentric ecliptic coordinates (apparent, ecliptic of date)
KEY_ECLIPTIC_LONGITUDE_GEOCENTRIC = "ecliptic_longitude_geocentric"
KEY_ECLIPTIC_LATITUDE_GEOCENTRIC = "ecliptic_latitude_geocentric"

# Ecliptic coordinates at lunations (geocentric, true-of-date)
KEY_ECLIPTIC_LONGITUDE_NEXT_FULL_MOON = "ecliptic_longitude_next_full_moon"
KEY_ECLIPTIC_LATITUDE_NEXT_FULL_MOON = "ecliptic_latitude_next_full_moon"
KEY_ECLIPTIC_LONGITUDE_NEXT_NEW_MOON = "ecliptic_longitude_next_new_moon"
KEY_ECLIPTIC_LATITUDE_NEXT_NEW_MOON = "ecliptic_latitude_next_new_moon"
KEY_ECLIPTIC_LONGITUDE_PREVIOUS_NEW_MOON = "ecliptic_longitude_previous_new_moon"
KEY_ECLIPTIC_LATITUDE_PREVIOUS_NEW_MOON = "ecliptic_latitude_previous_new_moon"
KEY_ECLIPTIC_LONGITUDE_PREVIOUS_FULL_MOON = "ecliptic_longitude_previous_full_moon"
KEY_ECLIPTIC_LATITUDE_PREVIOUS_FULL_MOON = "ecliptic_latitude_previous_full_moon"

# Next event instants (aware UTC datetimes rounded to the minute)
KEY_NEXT_RISE = "next_rise"
KEY_NEXT_SET = "next_set"
KEY_NEXT_APOGEE = "next_apogee"
KEY_NEXT_PERIGEE = "next_perigee"
KEY_NEXT_FIRST_QUARTER = "next_first_quarter"
KEY_NEXT_FULL_MOON = "next_full_moon"
KEY_NEXT_LAST_QUARTER = "next_last_quarter"
KEY_NEXT_NEW_MOON = "next_new_moon"

# Previous event instants (aware UTC datetimes rounded to the minute)
KEY_PREVIOUS_RISE = "previous_rise"
KEY_PREVIOUS_SET = "previous_set"
KEY_PREVIOUS_APOGEE = "previous_apogee"
KEY_PREVIOUS_PERIGEE = "previous_perigee"
KEY_PREVIOUS_FIRST_QUARTER = "previous_first_quarter"
KEY_PREVIOUS_FULL_MOON = "previous_full_moon"
KEY_PREVIOUS_LAST_QUARTER = "previous_last_quarter"
KEY_PREVIOUS_NEW_MOON = "previous_new_moon"

# Lunation names (strings)
KEY_NEXT_FULL_MOON_NAME = "next_full_moon_name"
KEY_NEXT_FULL_MOON_ALT_NAMES = "next_full_moon_alt_names"
KEY_PREVIOUS_FULL_MOON_NAME = "previous_full_moon_name"
KEY_PREVIOUS_FULL_MOON_ALT_NAMES = "previous_full_moon_alt_names"

# Binary sensor flag
KEY_ABOVE_HORIZON = "above_horizon"

# Extra state attributes
ATTR_NEXT_UPDATE = "next_update"

# Zodiac sign sensors (strings)
KEY_ZODIAC_SIGN_CURRENT_MOON = "zodiac_sign_current_moon"
KEY_ZODIAC_SIGN_NEXT_FULL_MOON = "zodiac_sign_next_full_moon"
KEY_ZODIAC_SIGN_NEXT_NEW_MOON = "zodiac_sign_next_new_moon"
KEY_ZODIAC_SIGN_PREVIOUS_FULL_MOON = "zodiac_sign_previous_full_moon"
KEY_ZODIAC_SIGN_PREVIOUS_NEW_MOON = "zodiac_sign_previous_new_moon"

# Zodiac degree sensors (floats, degrees within sign 0..30)
KEY_ZODIAC_DEGREE_CURRENT_MOON = "zodiac_degree_current_moon"
KEY_ZODIAC_DEGREE_NEXT_FULL_MOON = "zodiac_degree_next_full_moon"
KEY_ZODIAC_DEGREE_NEXT_NEW_MOON = "zodiac_degree_next_new_moon"
KEY_ZODIAC_DEGREE_PREVIOUS_FULL_MOON = "zodiac_degree_previous_full_moon"
KEY_ZODIAC_DEGREE_PREVIOUS_NEW_MOON = "zodiac_degree_previous_new_moon"

# Suggested display precision defaults (used in sensor.py)
PRECISION_AZIMUTH = 2
PRECISION_ELEVATION = 2
PRECISION_ILLUMINATION = 1
PRECISION_DISTANCE = 0
PRECISION_PARALLAX = 2
PRECISION_TILT = 1
PRECISION_ECL_TOPO = 3
PRECISION_ECL_GEO = 3
PRECISION_ZODIAC_DEGREE = 2

# Astronomical search parameters
# Phase angle distance to a principal phase within which its name is reported;
# the Moon covers about 3 degrees of phase angle in six hours.
PRINCIPAL_PHASE_WINDOW_DEG = 3.0

# Altitude of the Moon center defining rise, set and the above-horizon state;
# the standard 34 arcminutes account for atmospheric refraction.
HORIZON_ALTITUDE_DEG = -34.0 / 60.0

# Rise and set search: the half-span widens until it holds the previous and next
# events; two days always suffice up to 60 degrees of latitude, while near the poles
# the Moon stays up or down for up to 27.8 days. A three-hour sampling step separates
# the culminations bracketing the crossings at any latitude; locating them within two
# minutes pins their altitude to a couple of arcseconds, enough to tell on which side
# of the horizon they lie. Each crossing is bisected to within a second, then
# interpolated linearly to the millisecond.
RISE_SET_SEARCH_DAYS: tuple[float, ...] = (2.0, 6.0, 15.0, 30.0)
CULMINATION_STEP_DAYS = 3.0 / 24.0
CULMINATION_EPSILON_DAYS = 120.0 / 86400.0
RISE_SET_EPSILON_DAYS = 1.0 / 86400.0

# Two lunations back so that the previous full moon can be recognized as a blue moon
PHASE_SEARCH_DAYS_BACK = 70.0
PHASE_SEARCH_DAYS_AHEAD = 40.0

# Apsis search: the Moon's distance extremes alternate every 13.8 days on average, so a
# three-day sampling step cannot skip one. The refinement stops at a ten-second bracket,
# far below the minute resolution of the published instants and coarse enough to keep
# the sampled distances apart from floating-point noise on the flat top of the curve.
APSIS_SEARCH_DAYS = 30.0
APSIS_STEP_DAYS = 3.0
APSIS_EPSILON_DAYS = 10.0 / 86400.0

# Fixed state code sets; they are also the ENUM options of the matching sensors
PHASE_CODES: tuple[str, ...] = (
    "new_moon",
    "waxing_crescent",
    "first_quarter",
    "waxing_gibbous",
    "full_moon",
    "waning_gibbous",
    "last_quarter",
    "waning_crescent",
)
ZODIAC_SIGNS: tuple[str, ...] = (
    "aries",
    "taurus",
    "gemini",
    "cancer",
    "leo",
    "virgo",
    "libra",
    "scorpio",
    "sagittarius",
    "capricorn",
    "aquarius",
    "pisces",
)
# Traditional full moon names indexed by Gregorian month, January first
FULL_MOON_NAMES: tuple[str, ...] = (
    "wolf_moon",
    "snow_moon",
    "worm_moon",
    "pink_moon",
    "flower_moon",
    "strawberry_moon",
    "buck_moon",
    "sturgeon_moon",
    "harvest_moon",
    "hunters_moon",
    "beaver_moon",
    "cold_moon",
)
