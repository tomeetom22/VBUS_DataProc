%% Import 30-minute data for Richardson number analysis
% Each element contains one daily MAT file. The loaded variables are kept in
% data, so their original names, timestamps, and dimensions are preserved.
clc, clear, close all;

% Inclusive UTC calendar dates; use [] to leave either end unbounded.
% Example: startDate = datetime(2026,11,1); endDate = datetime(2026,12,7);
startDate = datetime(2026,10,10);
endDate = datetime(2026,10,20);
assert(isempty(startDate) || (isdatetime(startDate) && isscalar(startDate) && ...
    ~isnat(startDate) && isempty(startDate.TimeZone)), ...
    'startDate must be [] or a scalar, timezone-free datetime representing UTC.');
assert(isempty(endDate) || (isdatetime(endDate) && isscalar(endDate) && ...
    ~isnat(endDate) && isempty(endDate.TimeZone)), ...
    'endDate must be [] or a scalar, timezone-free datetime representing UTC.');
if ~isempty(startDate), startDate = dateshift(startDate, 'start', 'day'); end
if ~isempty(endDate), endDate = dateshift(endDate, 'start', 'day'); end
assert(isempty(startDate) || isempty(endDate) || startDate <= endDate, ...
    'startDate must be on or before endDate.');

tallTowerDir = '/Users/tomw/Documents/VBUS/LEMSv3/Data/FleetBlock_Data/TallTower/siteTallTower/output30';
popUpDir = '/Users/tomw/Documents/VBUS/LEMSv3/Data/FleetBlock_Data/PopUp/sitePopUp/output30';

tallTower = loadDailyFiles(tallTowerDir, ...
    {'TallTower_30minAvg_LPF_LinDet_*.mat', ...
     'TallTowerConverted_30minAvg_LPF_LinDet_*.mat'});
popUp = loadDailyFiles(popUpDir, 'PopUp_30minAvg_LPF_LinDet_*.mat');


%% Gradient Richardson number
% Ri = (g/theta_s) * (dtheta_s/dz) / ((du/dz)^2 + (dv/dz)^2).
% theta_s is UTESpac's sonic potential temperature, converted to kelvin.
% Both sites: two-point finite differences between adjacent heights.
g = 9.81;            % m/s^2
[tallTowerRi, tallTowerShear2, tallTowerGradients] = computeLayerRi(tallTower, [2 5 10 17.5], g);
[popUpRi, popUpShear2, popUpGradients] = computeLayerRi(popUp, [2 5], g);
% Filter actual timestamps, including records crossing a file-date boundary.
tallTowerRi = selectDateRange(tallTowerRi, startDate, endDate);
tallTowerShear2 = selectDateRange(tallTowerShear2, startDate, endDate);
tallTowerGradients = selectDateRange(tallTowerGradients, startDate, endDate);
popUpRi = selectDateRange(popUpRi, startDate, endDate);
popUpShear2 = selectDateRange(popUpShear2, startDate, endDate);
popUpGradients = selectDateRange(popUpGradients, startDate, endDate);
assert(height(tallTowerRi) > 0, 'No TallTower timestamps in the selected date range.');
assert(height(popUpRi) > 0, 'No PopUp timestamps in the selected date range.');

% Use the direction at the lower sensor of each layer, matched by timestamp.
tallDirection = layerDirections(tallTower, tallTowerRi.Time, [2 5 10]);
popUpDirection = layerDirections(popUp, popUpRi.Time, 2);
tallSector = directionMedians(tallDirection, tallTowerRi{:,:});
popUpSector = directionMedians(popUpDirection, popUpRi{:,:});
sectorValues = [tallSector(:); popUpSector(:); 0];
sectorValues = sectorValues(isfinite(sectorValues));
low = min(sectorValues); high = max(sectorValues);
if low == high, low = low - 1; high = high + 1; end
radialTicks = linspace(low, high, 5);
figure
polarLayout = tiledlayout(1,2);
ax = polaraxes(polarLayout); ax.Layout.Tile = 1;
plotRiPolar(ax, tallSector, radialTicks, {'2–5 m','5–10 m','10–17.5 m'});
title(ax, 'Tall Tower')
ax = polaraxes(polarLayout); ax.Layout.Tile = 2;
plotRiPolar(ax, popUpSector, radialTicks, {'2–5 m'});
title(ax, 'PopUp')
title(polarLayout, 'Median Ri_g by wind direction (15° sectors)')

%% Plotting

bins = linspace(-15,30,1000);
figure
hold on
ksdensity(tallTowerRi.Ri_2_to_5,bins)
ksdensity(tallTowerRi.Ri_5_to_10,bins)
ksdensity(tallTowerRi.Ri_10_to_17p5,bins)
legend("Ri_g 2–5 m", "Ri_g 5–10 m", "Ri_g 10–17.5 m")
hold off
grid on
xlabel('Ri_g')
ylabel('Density')
title("Tall Tower Ri_g")
xlim([-5,15])

% Time series of each derivative in the three TallTower layers.
figure
layout = tiledlayout(4,1);
labels = {'du/dz (s^{-1})', 'dv/dz (s^{-1})', 'd\theta_s/dz (K m^{-1})', 'd|U|/dz (s^{-1})'};
for j = 1:4
    ax = nexttile;
    plot(ax, tallTowerGradients.Time, tallTowerGradients{:,j:4:end})
    ylabel(ax, labels{j})
    grid(ax, 'on')
end
legend(ax, '2–5 m', '5–10 m', '10–17.5 m')
xlabel(layout, 'Time')
title(layout, 'Tall Tower vertical gradients')

% PopUp derivatives are two-point estimates for the 2–5 m layer.
figure
layout = tiledlayout(4,1);
for j = 1:4
    ax = nexttile;
    plot(ax, popUpGradients.Time, popUpGradients{:,j})
    ylabel(ax, labels{j})
    grid(ax, 'on')
end
xlabel(layout, 'Time')
title(layout, 'PopUp vertical gradients, 2–5 m')


bins = linspace(-30,10,1000);
figure
hold on
ksdensity(popUpRi.Ri_2_to_5, bins)
legend("Ri_g 2m-5m")
grid on
xlabel('Ri_g')
ylabel('Density')
title("Pop-Up Ri_g")
hold off
xlim([-10,5])

% Median 24-hour cycles in 30-minute UTC bins, across the selected dates.
% The values are grouped by timestamp, including the hour ending a period.
[utcHour, tallTowerRiMean] = medianUtcCycle(tallTowerRi);
[~, popUpRiMean] = medianUtcCycle(popUpRi);
[~, tallTowerGradientMean] = medianUtcCycle(tallTowerGradients);
[~, popUpGradientMean] = medianUtcCycle(popUpGradients);

figure
layout = tiledlayout(2,1);
ax = nexttile;
plot(ax, utcHour, tallTowerRiMean)
hold on
xregion(14,23.5,'FaceColor',[1 0.9 0.5],'FaceAlpha',0.3)
xregion(0,2,'FaceColor',[1 0.9 0.5],'FaceAlpha',0.3)
hold off
legend(ax, '2–5 m', '5–10 m', '10–17.5 m')
ylabel(ax, 'Median Ri_g')
title(ax, 'Tall Tower')
grid(ax, 'on')
xlim(ax, [0 23.5])
ax = nexttile;
plot(ax, utcHour, popUpRiMean)
hold on
xregion(14,23.5,'FaceColor',[1 0.9 0.5],'FaceAlpha',0.3)
xregion(0,2,'FaceColor',[1 0.9 0.5],'FaceAlpha',0.3)
hold off
ylabel(ax, 'Median Ri_g')
title(ax, 'PopUp, 2–5 m')
grid(ax, 'on')
xlim(ax, [0 23.5])
xlabel(layout, 'Hour of day (UTC)')
title(layout, 'Median 24-hour Richardson-number cycle')

figure
layout = tiledlayout(4,2);
for j = 1:4
    ax = nexttile;
    plot(ax, utcHour, tallTowerGradientMean(:,j:4:end))
    ylabel(ax, labels{j})
    if j == 1
        title(ax, 'Tall Tower')
        legend(ax, '2–5 m', '5–10 m', '10–17.5 m')
    end
    grid(ax, 'on')
    xlim(ax, [0 24])
    ax = nexttile;
    plot(ax, utcHour, popUpGradientMean(:,j))
    if j == 1, title(ax, 'PopUp, 2–5 m'); end
    grid(ax, 'on')
    xlim(ax, [0 24])
end
xlabel(layout, 'Hour of day (UTC)')
title(layout, 'Median 24-hour gradient cycles')

%% Data Loader

function direction = layerDirections(dailyData, targetTime, lowerHeights)
    direction = nan(numel(targetTime), numel(lowerHeights));
    for i = 1:numel(dailyData)
        out = dailyData(i).data.output;
        data = out.spdAndDir;
        valid = isfinite(data(:,1));
        time = datetime(data(valid,1), 'ConvertFrom', 'datenum');
        [found, rows] = ismember(time, targetTime);
        header = string(out.spdAndDirHeader(1,:));
        for h = 1:numel(lowerHeights)
            name = string(lowerHeights(h)) + "m Direction [deg]";
            col = find(strcmpi(strtrim(header), name));
            assert(isscalar(col), 'Missing or ambiguous direction header: %s', name);
            values = data(valid,col);
            direction(rows(found),h) = values(found);
        end
    end
end

function medians = directionMedians(direction, values)
    medians = nan(24, size(values,2));
    for h = 1:size(values,2)
        valid = isfinite(direction(:,h)) & isfinite(values(:,h));
        sector = mod(floor((mod(direction(:,h),360)+7.5)/15),24) + 1;
        for k = 1:24
            medians(k,h) = median(values(valid & sector == k,h), 'omitnan');
        end
    end
end

function plotRiPolar(ax, medians, ticks, labels)
    angles = deg2rad((0:24)*15);
    hold(ax, 'on')
    for h = 1:size(medians,2)
        polarplot(ax, angles, [medians(:,h); medians(1,h)] - ticks(1), ...
            '-o', 'MarkerSize', 3);
    end
    polarplot(ax, linspace(0,2*pi,361), repmat(-ticks(1),1,361), ...
        'k:', 'HandleVisibility', 'off');
    ax.ThetaZeroLocation = 'top';
    ax.ThetaDir = 'clockwise';
    rlim(ax, [0 ticks(end)-ticks(1)]);
    rticks(ax, ticks-ticks(1));
    rticklabels(ax, compose('%.2g', ticks));
    legend(ax, labels, 'Location', 'bestoutside');
    hold(ax, 'off')
end

function [utcHour, meanValues] = medianUtcCycle(data)
    time = data.Properties.RowTimes;
    values = data{:,:};
    bin = floor((hour(time)*60 + minute(time))/30) + 1;
    utcHour = (0:47)'/2;
    meanValues = nan(48, size(values,2));
    for k = 1:48
        inBin = bin == k;
        localValues = values(inBin,:);
        localValues(~isfinite(localValues)) = NaN;
        meanValues(k,:) = median(localValues, 1, 'omitnan');
    end
end

function selected = selectDateRange(data, startDate, endDate)
    time = data.Properties.RowTimes;
    keep = true(size(time));
    if ~isempty(startDate), keep = keep & time >= startDate; end
    if ~isempty(endDate), keep = keep & time < endDate + days(1); end
    selected = data(keep, :);
end

function dailyData = loadDailyFiles(folder, pattern)
    if ~isfolder(folder)
        error('Data folder does not exist: %s', folder);
    end

    % Earlier patterns have priority when more than one file has the same date.
    if ischar(pattern) || isstring(pattern), pattern = cellstr(pattern); end
    files = [];
    seenDates = {};
    for p = 1:numel(pattern)
        candidates = dir(fullfile(folder, pattern{p}));
        for j = 1:numel(candidates)
            dateText = regexp(candidates(j).name, '\d{4}_\d{2}_\d{2}(?=\.mat$)', 'match', 'once');
            assert(~isempty(dateText), 'Cannot find a date in %s.', candidates(j).name);
            if any(strcmp(seenDates, dateText))
                fprintf('Skipping duplicate date %s: %s\n', dateText, candidates(j).name);
                continue
            end
            files = [files; candidates(j)]; %#ok<AGROW>
            seenDates{end+1} = dateText; %#ok<AGROW>
        end
    end
    if isempty(files)
        error('No matching data files found in %s', folder);
    end
    [~, order] = sort(seenDates);
    files = files(order);

    dailyData = struct('fileName', cell(numel(files), 1), ...
                       'data', cell(numel(files), 1));
    for i = 1:numel(files)
        dailyData(i).fileName = files(i).name;
        dailyData(i).data = load(fullfile(folder, files(i).name));
    end
    fprintf('Loaded %d files from %s\n', numel(files), folder);
    fprintf('File dates: %s to %s\n', seenDates{order(1)}, seenDates{order(end)});
end

function [riTable, shearTable, gradientTable] = computeLayerRi(dailyData, heights, g)
    % Locate columns by their saved headers, including when heights are in
    % separate instrument tables. Synchronize using their timestamps.
    dailyTables = cell(numel(dailyData), 1);
    for d = 1:numel(dailyData)
        out = dailyData(d).data.output;
        allFields = fieldnames(out);
        series = cell(1, 3*numel(heights));
        names = cell(1, numel(series));
        k = 0;
        for h = 1:numel(heights)
            for prefix = ["Ux_", "Uy_", "T_Sonic_"]
                k = k + 1;
                if prefix == "T_Sonic_"
                    wanted = string(heights(h)) + "m Tson_Potential_Temperature [degC]";
                else
                    wanted = prefix + string(heights(h));
                end
                names{k} = sprintf('v%d', k);
                found = 0;
                for f = 1:numel(allFields)
                    field = allFields{f};
                    if ~endsWith(field, 'Header'), continue; end
                    if prefix == "T_Sonic_" && ~strcmp(field, 'derivedTHeader'), continue; end
                    dataField = extractBefore(string(field), strlength(field)-5);
                    if ~isfield(out, dataField), continue; end
                    header = string(out.(field)(1, :));
                    col = find(strcmpi(strtrim(header), wanted));
                    if isempty(col), continue; end
                    assert(isscalar(col) && found == 0, ...
                        'Ambiguous header %s in %s.', wanted, dailyData(d).fileName);
                    matrix = out.(dataField);
                    assert(isnumeric(matrix) && size(matrix, 2) >= col, ...
                        'Invalid data for %s in %s.', wanted, dailyData(d).fileName);
                    validTime = isfinite(matrix(:, 1));
                    time = datetime(matrix(validTime, 1), 'ConvertFrom', 'datenum');
                    values = matrix(validTime, col);
                    assert(numel(unique(time)) == numel(time), ...
                        'Duplicate timestamps for %s in %s.', wanted, dailyData(d).fileName);
                    series{k} = timetable(time, values, 'VariableNames', names(k));
                    found = 1;
                end
                assert(found == 1, 'Header %s not found in %s.', wanted, dailyData(d).fileName);
            end
        end
        aligned = synchronize(series{:}, 'union');
        n = height(aligned);
        nResults = numel(heights) - 1;
        layerNames = cell(1, nResults);
        ri = nan(n, numel(layerNames));
        shear2 = ri;
        gradients = nan(n, 4*nResults);
        gradientNames = cell(1, 4*nResults);
        gradientPrefixes = {'dUdz', 'dVdz', 'dTdz', 'dSpeedDz'};
        u = aligned{:,1:3:end};
        v = aligned{:,2:3:end};
        temperature = aligned{:,3:3:end} + 273.15;
        % Each row is a time step; each column is an adjacent layer.
        dz = diff(heights);
        dudz = diff(u, 1, 2) ./ dz;
        dvdz = diff(v, 1, 2) ./ dz;
        dTdz = diff(temperature, 1, 2) ./ dz;
        % Gradient of horizontal mean wind speed, not vector shear magnitude.
        dSpeedDz = diff(hypot(u, v), 1, 2) ./ dz;
        for h = 1:numel(layerNames)
            tempRef = (temperature(:,h) + temperature(:,h+1))/2;
            suffix = sprintf('%s_to_%s', heightLabel(heights(h)), heightLabel(heights(h+1)));
            du = dudz(:,h);
            dv = dvdz(:,h);
            dT = dTdz(:,h);
            gradients(:,4*(h-1)+(1:4)) = [du, dv, dT, dSpeedDz(:,h)];
            for j = 1:4
                gradientNames{4*(h-1)+j} = sprintf('%s_%s', ...
                    gradientPrefixes{j}, suffix);
            end
            shear2(:,h) = du.^2 + dv.^2;
            ri(:,h) = (g./tempRef).*dT./shear2(:,h);
            ri(~isfinite(ri(:,h)) | tempRef <= 0 | shear2(:,h) == 0, h) = NaN;
            layerNames{h} = ['Ri_', suffix];
        end
        dailyTables{d} = struct('Time', aligned.Properties.RowTimes, ...
            'Ri', ri, 'Shear2', shear2, 'Gradients', gradients);
    end
    times = vertcat(dailyTables{:});
    allTime = vertcat(times.Time);
    allRi = vertcat(times.Ri);
    allShear = vertcat(times.Shear2);
    allGradients = vertcat(times.Gradients);
    [allTime, order] = sort(allTime);
    riTable = array2timetable(allRi(order,:), 'RowTimes', allTime, 'VariableNames', layerNames);
    shearTable = array2timetable(allShear(order,:), 'RowTimes', allTime, 'VariableNames', layerNames);
    gradientTable = array2timetable(allGradients(order,:), 'RowTimes', allTime, 'VariableNames', gradientNames);
end

function label = heightLabel(z)
    label = strrep(num2str(z), '.', 'p');
end
