%% Import 30-minute data for stability analysis
% Each element contains one daily MAT file. The loaded variables are kept in
% data, so their original names, timestamps, and dimensions are preserved.
clc, clear, close all;

% Inclusive UTC calendar dates for all plots; [] leaves that end unbounded.
startDate = [];
endDate = [];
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


%% Plotting and analysis

% Grab the L data (Tson, 2m)
popUpL_2m = zeros([48,size(popUp)]);
popUpL_5m = zeros([48,size(popUp)]);
popUpDirection = nan(48*length(popUp), 2);

popUpTime = datetime.empty(0,1);

for i = 1:length(popUp)
    popUpL_2m(:,i) = popUp(i).data.output.LObukhov(:,2);
    popUpL_5m(:,i) = popUp(i).data.output.LObukhov(:,4);
    popUpDirection((i-1)*48+(1:48),:) = alignedDirections(popUp(i).data.output, [2 5]);
    popUpTime = [popUpTime; datetime(popUp(i).data.output.LObukhov(:,1),"ConvertFrom","datenum")];
end
% flatten
popUpL_2m = popUpL_2m(:);
popUpL_5m = popUpL_5m(:);
popUpTime = popUpTime(:);

% Grab the L data from TT (Tson, 2m)
tallTowerL_2m = zeros([48,size(tallTower)]);
tallTowerL_5m = zeros([48,size(tallTower)]);
tallTowerL_10m = zeros([48,size(tallTower)]);
tallTowerL_18m = zeros([48,size(tallTower)]);
tallTowerDirection = nan(48*length(tallTower), 4);
tallTowerTime = datetime.empty(0,1);

for i = 1:length(tallTower)
    tallTowerL_2m(:,i) = tallTower(i).data.output.LObukhov(:,2);
    tallTowerL_5m(:,i) = tallTower(i).data.output.LObukhov(:,4);
    tallTowerL_10m(:,i) = tallTower(i).data.output.LObukhov(:,6);
    tallTowerL_18m(:,i) = tallTower(i).data.output.LObukhov(:,8);
    tallTowerDirection((i-1)*48+(1:48),:) = alignedDirections(tallTower(i).data.output, [2 5 10 17.5]);
    tallTowerTime = [tallTowerTime; datetime(tallTower(i).data.output.LObukhov(:,1),"ConvertFrom","datenum")];
end
% flatten
tallTowerL_2m = tallTowerL_2m(:);
tallTowerL_5m = tallTowerL_5m(:);
tallTowerL_10m = tallTowerL_10m(:);
tallTowerL_18m = tallTowerL_18m(:);
tallTowerTime = tallTowerTime(:);

% Select timestamps after loading, including those crossing a file date.
popUpKeep = inDateRange(popUpTime, startDate, endDate);
popUpTime = popUpTime(popUpKeep);
popUpL_2m = popUpL_2m(popUpKeep);
popUpL_5m = popUpL_5m(popUpKeep);
popUpDirection = popUpDirection(popUpKeep,:);
tallTowerKeep = inDateRange(tallTowerTime, startDate, endDate);
tallTowerTime = tallTowerTime(tallTowerKeep);
tallTowerL_2m = tallTowerL_2m(tallTowerKeep);
tallTowerL_5m = tallTowerL_5m(tallTowerKeep);
tallTowerL_10m = tallTowerL_10m(tallTowerKeep);
tallTowerL_18m = tallTowerL_18m(tallTowerKeep);
tallTowerDirection = tallTowerDirection(tallTowerKeep,:);
assert(~isempty(popUpTime) && ~isempty(tallTowerTime), ...
    'Both sites must have timestamps in the selected date range.');

%% Median 24-hour cycle of z/L in 30-minute UTC bins
[utcHour, tallTowerMedian] = medianUtcCycle(tallTowerTime, ...
    [2./tallTowerL_2m, 5./tallTowerL_5m, ...
     10./tallTowerL_10m, 17.5./tallTowerL_18m]);
[~, popUpMedian] = medianUtcCycle(popUpTime, ...
    [2./popUpL_2m, 5./popUpL_5m]);

figure
layout = tiledlayout(2,1);
ax = nexttile;
plot(ax, utcHour, tallTowerMedian)
legend(ax, '2 m', '5 m', '10 m', '17.5 m')
ylabel(ax, 'Median z/L')
title(ax, 'Tall Tower')
grid(ax, 'on')
xlim(ax, [0 24])
ax = nexttile;
plot(ax, utcHour, popUpMedian)
legend(ax, '2 m', '5 m')
ylabel(ax, 'Median z/L')
title(ax, 'PopUp')
grid(ax, 'on')
xlim(ax, [0 24])
xlabel(layout, 'Hour of day (UTC)')
title(layout, 'Median 24-hour stability cycle')

%% Median signed stability by wind direction, in 15-degree sectors
tallZeta = [2./tallTowerL_2m, 5./tallTowerL_5m, ...
    10./tallTowerL_10m, 17.5./tallTowerL_18m];
popUpZeta = [2./popUpL_2m, 5./popUpL_5m];
tallSector = directionMedians(tallTowerDirection, tallZeta);
popUpSector = directionMedians(popUpDirection, popUpZeta);
% Polar radii cannot be negative: shift both panels by the same amount and
% label their radial ticks with the original signed z/L values.
sectorValues = [tallSector(:); popUpSector(:); 0];
sectorValues = sectorValues(isfinite(sectorValues));
low = min(sectorValues); high = max(sectorValues);
if low == high, low = low - 1; high = high + 1; end
radialTicks = linspace(low, high, 5);
figure
polarLayout = tiledlayout(1,2);
ax = polaraxes(polarLayout); ax.Layout.Tile = 1;
plotStabilityPolar(ax, tallSector, radialTicks, {'2 m','5 m','10 m','17.5 m'});
title(ax, 'Tall Tower')
ax = polaraxes(polarLayout); ax.Layout.Tile = 2;
plotStabilityPolar(ax, popUpSector, radialTicks, {'2 m','5 m'});
title(ax, 'PopUp')
title(polarLayout, 'Median z/L by wind direction (15° sectors)')

% Plot PU
bins = linspace(-10,10,500);
[f, xi] = ksdensity(2./popUpL_2m,bins);

figure;
plot(xi,f);
hold on
ksdensity(5./popUpL_5m,bins)
hold off
grid on
xlabel('z/L')
ylabel('Density')
%set(gca, 'YScale', 'log')
title('PopUp PDF')
xlim([-6,6])
xline(-0.1,'--r')
xline(0.1,'--r')
legend("2m T_{son}", "5m T_{son}","\zeta=-0.1","\zeta=0.1")

% Plot PU Night/Day
figure
hold on
isDayTime = popUpTime.Hour > 14 | popUpTime.Hour <= 2;
ksdensity(2./popUpL_2m(isDayTime),bins)
ksdensity(2./popUpL_2m(~isDayTime),bins)
ksdensity(5./popUpL_5m(isDayTime),bins)
ksdensity(5./popUpL_5m(~isDayTime),bins)
title("PopUp Day/Night")

legend("2m Day", "2m Night", "5m day", "5m Night")

hold off
grid on
xlim([-2,2])


% Plot TT
[f, xi,bw] = ksdensity(2./tallTowerL_2m,bins);
disp(bw)
figure
plot(xi,f)
hold on
ksdensity(5./tallTowerL_5m,bins);
ksdensity(10./tallTowerL_10m,bins);
ksdensity(17.5./tallTowerL_18m,bins);
xline(-0.1,'--r')
xline(0.1,'--r')
legend("2m T_{son}", "5m T_{son}", "10m T_{son}", "17.5m T_{son}","\zeta=-0.1","\zeta=0.1")
grid on
title('Tall Tower PDF')
xlabel('z/L')
ylabel('Density')
xlim([-1.5,1.5])

%symlog(gca,'x',-6)

hold off

% Plot TT Night/Day
isTallTowerDayTime = tallTowerTime.Hour >= 14 | tallTowerTime.Hour <= 2;
figure
hold on
ksdensity(2./tallTowerL_2m(isTallTowerDayTime),bins)
ksdensity(2./tallTowerL_2m(~isTallTowerDayTime),bins)
ksdensity(5./tallTowerL_5m(isTallTowerDayTime),bins)
ksdensity(5./tallTowerL_5m(~isTallTowerDayTime),bins)
ksdensity(10./tallTowerL_10m(isTallTowerDayTime),bins)
ksdensity(10./tallTowerL_10m(~isTallTowerDayTime),bins)
ksdensity(17.5./tallTowerL_18m(isTallTowerDayTime),bins)
ksdensity(17.5./tallTowerL_18m(~isTallTowerDayTime),bins)
legend("2m Day", "2m Night", "5m Day", "5m Night", ...
       "10m Day", "10m Night", "17.5m Day", "17.5m Night")
hold off
grid on
xlabel('z/L')
ylabel('Density')
title('Tall Tower Day/Night PDF')
xlim([-2,2])

% Plot CDF for Tall Tower
figure
hold on
ecdf(2./tallTowerL_2m)
ecdf(5./tallTowerL_5m)
ecdf(10./tallTowerL_10m)
ecdf(17.5./tallTowerL_18m)
xlim([-5,5])
legend("2m","5m","10m","17.5m")
xlabel("z/L")
ylabel("CDF")
title("Tall Tower")
hold off

% Plot CDF for PopUp
figure
hold on
ecdf(2./popUpL_2m)
ecdf(5./popUpL_5m)
xlim([-2.5,2.5])
legend("2m","5m")
xlabel("z/L")
ylabel("CDF")
title("Pop Up CDF")
hold off

%%  Compute and Print statistics

% PU Stats
fprintf("PU 2m Median: %.3e, Skew: %.3f, Kurtosis: %.3f, std: %.3f\n", median(2./popUpL_2m,"omitnan"), skewness(2./popUpL_2m),kurtosis(2./popUpL_2m), std(2./popUpL_2m));
fprintf("PU 5m Median: %.3e, Skew: %.3f, Kurtosis: %.3f\n\n", median(5./popUpL_5m,"omitnan"), skewness(5./popUpL_5m),kurtosis(5./popUpL_5m));


% TT Stats
fprintf("TT 2m Median: %.3e, Skew: %.3f, Kurtosis: %.3f\n", median(2./tallTowerL_2m,"omitnan"), skewness(2./tallTowerL_2m),kurtosis(2./tallTowerL_2m));
fprintf("TT 5m Median: %.3e, Skew: %.3f, Kurtosis: %.3f\n", median(5./tallTowerL_5m,"omitnan"), skewness(5./tallTowerL_5m),kurtosis(5./tallTowerL_5m));
fprintf("TT 10m Median: %.3e, Skew: %.3f, Kurtosis: %.3f\n", median(10./tallTowerL_10m,"omitnan"), skewness(10./tallTowerL_10m),kurtosis(10./tallTowerL_10m));
fprintf("TT 17.5m Median: %.3e, Skew: %.3f, Kurtosis: %.3f\n\n", median(17.5./tallTowerL_18m,"omitnan"), skewness(17.5./tallTowerL_18m),kurtosis(17.5./tallTowerL_18m));

%figure
%histogram(10./tallTowerL_10m,'Normalization','pdf','NumBins',1000)

%% Data Loader

function direction = alignedDirections(out, heights)
% Match direction to the L timestamps rather than assuming identical rows.
direction = nan(size(out.LObukhov,1), numel(heights));
[found, row] = ismember(out.LObukhov(:,1), out.spdAndDir(:,1));
headers = string(out.spdAndDirHeader(1,:));
for h = 1:numel(heights)
    name = string(heights(h)) + "m Direction [deg]";
    col = find(strcmpi(strtrim(headers), name));
    assert(isscalar(col), 'Missing or ambiguous wind direction header: %s', name);
    direction(found,h) = out.spdAndDir(row(found),col);
end
end

function medians = directionMedians(direction, zeta)
% Sector centers are 0, 15, ..., 345 degrees; north wraps around 360.
medians = nan(24, size(zeta,2));
for h = 1:size(zeta,2)
    valid = isfinite(direction(:,h)) & isfinite(zeta(:,h));
    sector = mod(floor((mod(direction(:,h),360)+7.5)/15),24) + 1;
    for k = 1:24
        medians(k,h) = median(zeta(valid & sector == k,h), 'omitnan');
    end
end
end

function plotStabilityPolar(ax, medians, ticks, labels)
angles = deg2rad((0:24)*15);
hold(ax, 'on')
for h = 1:size(medians,2)
    values = [medians(:,h); medians(1,h)] - ticks(1);
    polarplot(ax, angles, values, '-o', 'MarkerSize', 3);
end
% Zero circle distinguishes positive (stable) and negative (unstable) values.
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

function keep = inDateRange(time, startDate, endDate)
keep = true(size(time));
if ~isempty(startDate), keep = keep & time >= startDate; end
if ~isempty(endDate), keep = keep & time < endDate + days(1); end
end

function [utcHour, meanValues] = medianUtcCycle(time, values)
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
