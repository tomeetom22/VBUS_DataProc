%% Load LEMS L1 data for gradient Richardson number analysis
clc, clear, close all;

% Inclusive UTC calendar dates; [] leaves either end unbounded.
startDate = [];
endDate = [];
if ~isempty(startDate), startDate = dateshift(startDate, 'start', 'day'); end
if ~isempty(endDate), endDate = dateshift(endDate, 'start', 'day'); end
assert(isempty(startDate) || isempty(endDate) || startDate <= endDate, ...
    'startDate must be on or before endDate.');

dataDir = '/Users/tomw/Documents/VBUS/LEMSv3/Data/FleetBlock_Data/Processed/__data_L1__';
stationIDs = compose('LEMS%02d', 1:9);
LEMS = struct();
for i = 1:numel(stationIDs)
    station = char(stationIDs(i));
    fileName = fullfile(dataDir, [station, '_L1.csv']);
    LEMS.(station) = loadLEMS(fileName, startDate, endDate);
    fprintf('%s: loaded %d records\n', station, numel(LEMS.(station).time));
end

%% Plotting

% First show profiles so we know what profile we can assume
fields = fieldnames(LEMS);
heights = [0 2 5]';
names = [];
zRi = linspace(0,5,100);
colors = [
    0.0000 0.4470 0.7410
    0.8500 0.3250 0.0980
    0.9290 0.6940 0.1250
    0.4940 0.1840 0.5560
    0.4660 0.6740 0.1880
    0.3010 0.7450 0.9330
    0.6350 0.0780 0.1840
    0.3000 0.3500 0.3000
    1.0000 1.0000 1.0000
    ];

figure
hold on
for station = 1:numel(fields)
    name = fields{station};
    names = [names;fields(station);fields(station)+" Fit"];
    
    [~, ~, ~, curve] = computeGrad(LEMS.(name), heights, zRi, 'velocity');
    plot(curve,zRi,'.-','Color',colors(station,:))

    if station > 7
        plot([0;median(LEMS.(name).windSpeed,2,'omitnan')],heights,'--','Color',colors(station,:))
        continue
    end

    plot([0;median(LEMS.(name).windSpeed,2,'omitnan')],heights)
end
legend(names,Location="northwest")
grid on
xlabel("Wind Speed (m/s)")
ylabel("Height (m)")
title("Wind Speed Profiles LEMS")
hold off


% Evaluate the median-profile estimate at and between the measurement heights.
figure
hold on
for station = 1:numel(fields)
    name = fields{station};
    names = [names; fields(station)];

    [Ri, dUdz, dThetaDz, theta] = computeRi(LEMS.(name), heights, zRi);
    plot(Ri,zRi,'.-','Color',colors(station,:))
end
grid on
symlog(gca,'x',-3)
legend(names)
xlabel("Ri_g")
ylabel("Height (m)")
title("Ri_g Profiles LEMS")
hold off


%% Data Import & Ri compute

function [Ri, dUdz, dThetaDz, theta] = computeRi(station, heights, z)
    [dUdz, dThetaDz, theta] = computeGrad(station, heights, z);
    Ri = (9.81 ./ theta) .* dThetaDz ./ dUdz.^2;
    Ri(~isfinite(Ri) | theta <= 0 | dUdz == 0 | abs(Ri)>abs(median(Ri,'all')*10)) = NaN;
    % This is a speed-shear proxy: it omits directional shear and is computed
    % from separately median-aggregated profiles, not instantaneous Ri_g.
end

function [dUdz, dThetaDz, theta, curve] = computeGrad(station, heights, z, curveType)
    % Optional curveType: 'velocity' returns m/s; 'temperature' returns °C.
    % Without curveType, the fourth output is empty. Curves are evaluated at z.
    if nargin < 4, curveType = ''; end
    assert(any(strcmpi(curveType, {'', 'velocity', 'temperature'})), ...
        'curveType must be velocity or temperature.');
    heights = heights(:);
    assert(numel(heights) == 3 && heights(1) == 0 && ...
        all(isfinite(heights)) && all(diff(heights) > 0), ...
        'heights must contain ground and two increasing sensor heights.');
    % U(z) = c*log(1 + z/l) + b*z, with U(0) = 0.
    l = 0.2; % m
    sensorHeights = heights(2:end);
    X = [log1p(sensorHeights./l), sensorHeights];
    speed = median(station.windSpeed, 2, 'omitnan');
    temp = median(station.temperature_C, 2, 'omitnan');
    assert(all(isfinite(speed)) && all(isfinite(temp)), ...
        'Both wind speed and both SHT temperature sensors need valid data.');
    coeff = X \ speed;
    c = coeff(1);
    b = coeff(2);
    dUdz = b + c./(l + z);

    % Linear air-temperature profile through the two SHT sensors; values
    % outside their heights are extrapolations. MLX remains available separately.
    % A common pressure factor cancels from (d theta/dz)/theta in Ri.
    temperatureGradient = diff(temp)./diff(sensorHeights);
    temperature = temp(1) + temperatureGradient.*(z-sensorHeights(1));
    theta = temperature + 273.15; % Kelvin proxy, not actual potential temperature
    dThetaDz = temperatureGradient .* ones(size(z));
    curve = [];
    if strcmpi(curveType, 'velocity')
        curve = c.*log1p(z./l) + b.*z;
    elseif strcmpi(curveType, 'temperature')
        curve = temperature;
    end
end

% Each station has its own UTC time vector; no time alignment or averaging
% is imposed. Sensor matrices have one row per sensor (0, then 1) and one
% column per time. Confirm sensor heights before calculating gradients.
% Example: LEMS.LEMS01.temperature_C(1,:) is SHT0 temperature.

function station = loadLEMS(fileName, startDate, endDate)
    fid = fopen(fileName, 'r');
    assert(fid ~= -1, 'Cannot open %s.', fileName);
    cleanup = onCleanup(@() fclose(fid));
    header = fgetl(fid);
    assert(ischar(header), 'Empty CSV file: %s.', fileName);
    names = strtrim(strsplit(header, ','));
    assert(strcmp(names{1}, '#timestamp'), 'Unexpected timestamp header in %s.', fileName);

    % Read the header explicitly because its leading # can be treated as a comment.
    opts = delimitedTextImportOptions('NumVariables', numel(names));
    opts.VariableNamingRule = 'preserve';
    opts.VariableNames = names;
    opts.VariableTypes = [{'string'}, repmat({'double'}, 1, numel(names)-1)];
    opts.DataLines = [2 Inf];
    opts.Delimiter = ',';
    data = readtable(fileName, opts);
    time = datetime(data.('#timestamp'), ...
        'InputFormat', 'yyyy-MM-dd HH:mm:ssXXX', 'TimeZone', 'UTC');
    time.TimeZone = ''; % UTC, matching the other analysis scripts.
    keep = ~isnat(time);
    if ~isempty(startDate), keep = keep & time >= startDate; end
    if ~isempty(endDate), keep = keep & time < endDate + days(1); end
    station.time = time(keep);
    data = data(keep,:);
    data.('#timestamp') = [];
    station.data = data; % All original L1 measurements, including pressure and QC fields.
    if ismember('MLX_IR_C', data.Properties.VariableNames)
        station.surfaceTemperature_C = data.MLX_IR_C';
    else
        station.surfaceTemperature_C = nan(1, height(data));
    end
    station.temperature_C = sensorMatrix(data, 'SHT%d_Amb_C');
    station.humidity_pct = sensorMatrix(data, 'SHT%d_Hum_Pct');
    station.windSpeed = sensorMatrix(data, 'Sonic%d_Spd');
    station.windDirection = sensorMatrix(data, 'Sonic%d_Dir');
    station.sonicTemperature = sensorMatrix(data, 'Sonic%d_Tmp');
end

function values = sensorMatrix(data, pattern)
    values = nan(2, height(data));
    for sensor = 0:1
        name = sprintf(pattern, sensor);
        if ismember(name, data.Properties.VariableNames)
            values(sensor+1,:) = data.(name)';
        end
    end
end
