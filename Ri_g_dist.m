%% Import 30-minute data for Richardson number analysis
% Each element contains one daily MAT file. The loaded variables are kept in
% data, so their original names, timestamps, and dimensions are preserved.
clc, clear, close all;

% Inclusive UTC calendar dates; use [] to leave either end unbounded.
% Example: startDate = datetime(2026,11,1); endDate = datetime(2026,12,7);
startDate = datetime(2026,10,1);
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
% Tall Tower: three-point quadratic derivatives via diffCenterVar.
% PopUp: two-point layer differences.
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

%% Plotting

bins = linspace(-15,30,1000);
figure
hold on
ksdensity(tallTowerRi.Ri_2m,bins)
ksdensity(tallTowerRi.Ri_5m,bins)
ksdensity(tallTowerRi.Ri_10m,bins)
ksdensity(tallTowerRi.Ri_17p5m,bins)
legend("Ri_g 2m", "Ri_g 5m", "Ri_g 10m", "Ri_g 17.5m")
hold off
grid on
xlabel('Ri_g')
ylabel('Density')
title("Tall Tower Ri_g")
xlim([-5,15])

% Time series of each derivative at the four TallTower measurement heights.
figure
layout = tiledlayout(3,1);
labels = {'du/dz (s^{-1})', 'dv/dz (s^{-1})', 'd\theta_s/dz (K m^{-1})'};
for j = 1:3
    ax = nexttile;
    plot(ax, tallTowerGradients.Time, tallTowerGradients{:,j:3:end})
    ylabel(ax, labels{j})
    grid(ax, 'on')
end
legend(ax, '2 m', '5 m', '10 m', '17.5 m')
xlabel(layout, 'Time')
title(layout, 'Tall Tower vertical gradients')

% PopUp derivatives are two-point estimates for the 2–5 m layer.
figure
layout = tiledlayout(3,1);
for j = 1:3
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

% Mean 24-hour cycles in 30-minute UTC bins, across the selected dates.
% The values are grouped by timestamp, including the hour ending a period.
[utcHour, tallTowerRiMean] = medianUtcCycle(tallTowerRi);
[~, popUpRiMean] = medianUtcCycle(popUpRi);
[~, tallTowerGradientMean] = medianUtcCycle(tallTowerGradients);
[~, popUpGradientMean] = medianUtcCycle(popUpGradients);

figure
layout = tiledlayout(2,1);
ax = nexttile;
plot(ax, utcHour, tallTowerRiMean)
legend(ax, '2 m', '5 m', '10 m', '17.5 m')
ylabel(ax, 'Median Ri_g')
title(ax, 'Tall Tower')
grid(ax, 'on')
xlim(ax, [0 24])
ax = nexttile;
plot(ax, utcHour, popUpRiMean)
ylabel(ax, 'Mean Ri_g')
title(ax, 'PopUp, 2–5 m')
grid(ax, 'on')
xlim(ax, [0 24])
xlabel(layout, 'Hour of day (UTC)')
title(layout, 'Mean 24-hour Richardson-number cycle')

figure
layout = tiledlayout(3,2);
for j = 1:3
    ax = nexttile;
    plot(ax, utcHour, tallTowerGradientMean(:,j:3:end))
    ylabel(ax, labels{j})
    if j == 1
        title(ax, 'Tall Tower')
        legend(ax, '2 m', '5 m', '10 m', '17.5 m')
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
title(layout, 'Mean 24-hour gradient cycles')

%% Data Loader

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
        if numel(heights) == 2
            nResults = 1;
        else
            nResults = numel(heights);
        end
        layerNames = cell(1, nResults);
        ri = nan(n, numel(layerNames));
        shear2 = ri;
        gradients = nan(n, 3*nResults);
        gradientNames = cell(1, 3*nResults);
        gradientPrefixes = {'dUdz', 'dVdz', 'dTdz'};
        u = aligned{:,1:3:end};
        v = aligned{:,2:3:end};
        temperature = aligned{:,3:3:end} + 273.15;
        if numel(heights) == 2
            dz = heights(2) - heights(1);
            dudz = (u(:,2) - u(:,1))/dz;
            dvdz = (v(:,2) - v(:,1))/dz;
            dTdz = (temperature(:,2) - temperature(:,1))/dz;
        else
            % Each row is a time step; columns correspond to heights.
            dudz = diffCenterVar(heights, u);
            dvdz = diffCenterVar(heights, v);
            dTdz = diffCenterVar(heights, temperature);
        end
        for h = 1:numel(layerNames)
            if numel(heights) == 2
                tempRef = (temperature(:,1) + temperature(:,2))/2;
                suffix = sprintf('%s_to_%s', heightLabel(heights(1)), heightLabel(heights(2)));
            else
                tempRef = temperature(:,h);
                suffix = [heightLabel(heights(h)), 'm'];
            end
            du = dudz(:,h);
            dv = dvdz(:,h);
            dT = dTdz(:,h);
            gradients(:,3*(h-1)+(1:3)) = [du, dv, dT];
            for j = 1:3
                gradientNames{3*(h-1)+j} = sprintf('%s_%s', ...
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
