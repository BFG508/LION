function jd = julianDay(year, month, day, UT)
%JULIANDAY Computes the Julian Date for a Gregorian calendar date and UT.
%
%   jd = julianDay(year, month, day, UT)
%
%   Inputs:
%       year  - Astronomical/Gregorian year (scalar integer)
%       month - Calendar month in [1, 12]
%       day   - Day of month (scalar number, typically integer in [1, 31])
%       UT    - Universal Time in decimal hours (default: 0)
%
%   Output:
%       jd    - Julian Date including the fractional day
%
%   Notes:
%       Uses the proleptic Gregorian calendar algorithm valid across
%       century boundaries (e.g., 1900 is not a leap year; 2000 is).

    arguments
        year (1, 1) double {mustBeFinite, mustBeInteger}
        month (1, 1) double {mustBeInteger, mustBeGreaterThanOrEqual(month, 1), mustBeLessThanOrEqual(month, 12)}
        day (1, 1) double {mustBeFinite, mustBeGreaterThanOrEqual(day, 1), mustBeLessThanOrEqual(day, 31)}
        UT (1, 1) double {mustBeFinite} = 0
    end

    a = fix((14 - month) / 12);
    y = year + 4800 - a;
    m = month + 12 * a - 3;

    % Julian Day Number at 12:00 UT on the given Gregorian date
    jdn = day ...
        + fix((153 * m + 2) / 5) ...
        + 365 * y ...
        + fix(y / 4) ...
        - fix(y / 100) ...
        + fix(y / 400) ...
        - 32045;

    % Shift from noon JDN to midnight (00:00 UT) and add fractional day
    jd = jdn - 0.5 + UT / 24;
end
