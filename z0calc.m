%% Aerodynamic roughness length from 30-minute UTESpac output
% Port of z0calc.py. Results are timetables: tallTowerZ0 and popUpZ0.
% Uses the 2 m sonic at each site. UTC end-of-period timestamps are rounded
% to the nearest half hour to align averages from different output tables.
clear; clc; close all;

% Inclusive UTC dates; [] means no limit. The full days are loaded first.
startDate = [];
endDate = [];
z = 2;              % Sonic height (m)
K = 0.41;           % von Karman constant used by z0calc.py

baseDir = '/Users/tomw/Documents/VBUS/LEMSv3/Data/FleetBlock_Data';
tallTowerDir = fullfile(baseDir, 'TallTower/siteTallTower/output30');
popUpDir = fullfile(baseDir, 'PopUp/sitePopUp/output30');

tallTowerData = loadSite(tallTowerDir, ...
    {'TallTower_30minAvg_LPF_LinDet_*.mat', ...
     'TallTowerConverted_30minAvg_LPF_LinDet_*.mat'}, z);
popUpData = loadSite(popUpDir, {'PopUp_30minAvg_LPF_LinDet_*.mat'}, z);
tallTowerData = selectDates(tallTowerData, startDate, endDate);
popUpData = selectDates(popUpData, startDate, endDate);

% Match the Python arrays: rows are times; columns are the two sites.
tallTowerData.Properties.VariableNames = {'TT_U', 'TT_Ustar', 'TT_L', 'TT_Dir'};
popUpData.Properties.VariableNames = {'PU_U', 'PU_Ustar', 'PU_L', 'PU_Dir'};
siteData = synchronize(tallTowerData, popUpData, 'union');
times = siteData.Properties.RowTimes;
velMag = [siteData.TT_U, siteData.PU_U];
allustar = [siteData.TT_Ustar, siteData.PU_Ustar];
MO = [siteData.TT_L, siteData.PU_L];
windDirection = [siteData.TT_Dir, siteData.PU_Dir];
z0_all = nan(numel(times), 2);

% Two passes
for run = 1:2

    fprintf("Running pass %d\n", run)

    if run > 1
        median_stored = median(z0_all,1,'omitnan');
        mean_stored = mean(z0_all,1,'omitnan');
        std_stored = std(z0_all,1,'omitnan');
    end

    for tstep = 1:numel(times)
        for site = 1:2
            if run>1 && tstep==1
                % Nice little print
                fprintf("Prev pass median: %.3e, std: %.3e \n", median_stored(site), std_stored(site))
            end

            if ~isfinite(velMag(tstep,site)) || ~isfinite(allustar(tstep,site)) || ...
                    allustar(tstep,site) <= 0 || isnan(MO(tstep,site)) || MO(tstep,site) == 0
                continue
            end
    
            if abs(z/MO(tstep,site)) < 0.01
                % Neutrally stratified
                z0_all(tstep,site) = z / exp(velMag(tstep,site)*K/allustar(tstep,site));
            elseif z/MO(tstep,site) > 0.01
                % Stable
                z0_all(tstep,site) = z / exp(velMag(tstep,site)*K/allustar(tstep,site) ...
                    - 4.7*z/MO(tstep,site));
                %z0_all(tstep,site) = NaN;
            elseif z/MO(tstep,site) < -0.01
                % Unstable
                x = (1 - 15*z/MO(tstep,site))^(1/4);
                z0_all(tstep,site) = z / exp(velMag(tstep,site)*K/allustar(tstep,site) ...
                    - (-2*log((1+x)/2) - log((1+x^2)/2) + 2*atan(x) - pi/2));
                %z0_all(tstep,site) = NaN;
            end

            % Check for large values
            if run > 1
                if(z0_all(tstep,site) > 2*std_stored(site) + median_stored(site) || z0_all(tstep,site) > 100*median_stored(site))
                    z0_all(tstep,site) = NaN;%median_stored(site);
                end
            end
    
            if ~isfinite(z0_all(tstep,site)) || z0_all(tstep,site) <= eps
                z0_all(tstep,site) = NaN;
            end
        end
    end
end

tallTowerZ0 = timetable(times, velMag(:,1), allustar(:,1), MO(:,1), z./MO(:,1), z0_all(:,1), windDirection(:,1), ...
    'VariableNames', {'WindSpeed_ms', 'Ustar_ms', 'L_m', 'Zeta', 'z0_m', 'WindDirection_deg'});
popUpZ0 = timetable(times, velMag(:,2), allustar(:,2), MO(:,2), z./MO(:,2), z0_all(:,2), windDirection(:,2), ...
    'VariableNames', {'WindSpeed_ms', 'Ustar_ms', 'L_m', 'Zeta', 'z0_m', 'WindDirection_deg'});

%% Plotting

% Scatter
figure
hold on
scatter(tallTowerZ0.times, tallTowerZ0.z0_m, 8, 'filled')
scatter(popUpZ0.times, popUpZ0.z0_m, 8, 'filled')
hold off
grid on
xlabel('Time (UTC)')
ylabel('z_0 (m)')
title('Aerodynamic roughness length, 2 m')
legend('Tall Tower', 'PopUp')

% PDF
bins = linspace(0,2,500);

figure
hold on
ksdensity(tallTowerZ0.z0_m,bins)
ksdensity(popUpZ0.z0_m,bins)
hold off
legend("Tall Tower","PopUp")
xlim([0,1])

fprintf('Tall Tower mean z0: %.6g m (%d valid values), STD: %.3f, Skew: %.3f, Kurt: %.3f\n', ...
    mean(tallTowerZ0.z0_m, 'omitnan'), sum(isfinite(tallTowerZ0.z0_m)), std(tallTowerZ0.z0_m,'omitnan'), skewness(tallTowerZ0.z0_m), kurtosis(tallTowerZ0.z0_m));
fprintf('PopUp mean z0: %.6g m (%d valid values), STD: %.3f, Skew: %.3f, Kurt: %.3f\n', ...
    mean(popUpZ0.z0_m, 'omitnan'), sum(isfinite(popUpZ0.z0_m)), std(tallTowerZ0.z0_m,'omitnan'), skewness(tallTowerZ0.z0_m), kurtosis(tallTowerZ0.z0_m));

%% !Experimental!
% Bin by wind direction
bin_size = 15; %deg
% Temporary comparison offset for both sites; set to 0 to use UTESpac values.
directionOffset = 180; % degrees, pending confirmation of sonic orientation
analysisDirection = mod(windDirection + directionOffset, 360);
assert(isscalar(bin_size) && isfinite(bin_size) && bin_size > 0 && ...
    abs(360/bin_size - round(360/bin_size)) < 1e-10, ...
    'bin_size must be positive and divide 360 degrees evenly.');
binCenters = (0:bin_size:360-bin_size)';
% Each bin is centered on its direction; 0 degrees wraps around north.
% Columns: direction center, number of valid pairs, median z0, and all z0 values.
directionBins = cell(1,2);
for site = 1:2
    dir = analysisDirection(:,site);
    valid = isfinite(dir) & isfinite(z0_all(:,site)) & velMag(:,site) > 0;
    binIndex = floor(mod(dir + bin_size/2, 360)/bin_size) + 1;
    count = zeros(numel(binCenters),1);
    medianZ0_m = nan(numel(binCenters),1);
    valuesZ0_m = cell(numel(binCenters),1);
    for b = 1:numel(binCenters)
        valuesZ0_m{b} = z0_all(valid & binIndex == b, site);
        count(b) = numel(valuesZ0_m{b});
        if count(b) > 0, medianZ0_m(b) = median(valuesZ0_m{b}); end
    end
    directionBins{site} = table(binCenters, count, medianZ0_m, valuesZ0_m, ...
        'VariableNames', {'Direction_deg', 'Count', 'MedianZ0_m', 'Z0Values_m'});
end
tallTowerDirectionBins = directionBins{1};
popUpDirectionBins = directionBins{2};

% Median z0 by wind direction; repeat north to close the polar curves.
angles = deg2rad([binCenters; 360]);
figure
ax = polaraxes;
ax.ThetaZeroLocation = 'top';
ax.ThetaDir = 'clockwise';
hold(ax, 'on')
polarplot(ax, angles, [tallTowerDirectionBins.MedianZ0_m; tallTowerDirectionBins.MedianZ0_m(1)], '-o')
polarplot(ax, angles, [popUpDirectionBins.MedianZ0_m; popUpDirectionBins.MedianZ0_m(1)], '-o')
hold(ax, 'off')
title(ax, 'Median z_0 (m) by wind direction')
legend(ax, 'Tall Tower', 'PopUp', 'Location', 'best')

% Directional counts for the same valid z0 samples as the median plot.
% Radial distance is the number of 30-minute records in each sector.
edges = deg2rad(-bin_size/2:bin_size:360-bin_size/2);
maxCount = max([tallTowerDirectionBins.Count; popUpDirectionBins.Count; 1]);
figure
layout = tiledlayout(1,3);
for site = 1:2
    ax = polaraxes(layout);
    ax.Layout.Tile = site;
    polarhistogram(ax, 'BinEdges', edges, 'BinCounts', directionBins{site}.Count')
    % Set the compass orientation after plotting, which can reset the axes.
    ax.ThetaZeroLocation = 'top';
    ax.ThetaDir = 'clockwise';
    rlim(ax, [0 maxCount])
    if site == 1
        title(ax, sprintf('Tall Tower (n = %d)', sum(directionBins{site}.Count)))
    else
        title(ax, sprintf('PopUp (n = %d)', sum(directionBins{site}.Count)))
    end
end
% Pool valid site observations; simultaneous measurements count once per site.
valid = isfinite(analysisDirection) & isfinite(z0_all) & isfinite(velMag) & velMag > 0;
combinedDirection = analysisDirection(valid);
combinedSpeed = velMag(valid);
ax = nexttile(layout, 3);
if isempty(combinedDirection)
    text(ax, 0.5, 0.5, 'No valid wind records', 'HorizontalAlignment', 'center');
    axis(ax, 'off')
elseif exist('WindRose', 'file') ~= 2
    text(ax, 0.5, 0.5, {'Daniel Pereira WindRose.m', 'not found on MATLAB path'}, ...
        'HorizontalAlignment', 'center');
    axis(ax, 'off')
    warning('Install Daniel Pereira WindRose.m and add it to the MATLAB path for the combined rose.');
else
    % Daniel Pereira's File Exchange WindRose; see its 'axes' option.
    plot(ax, [], [])
    WindRose(combinedDirection, combinedSpeed, 'axes', ax, ...
        'anglenorth', 0, 'angleeast', 90, 'TitleString', 'Combined sites');
end
title(layout, 'Wind roses for valid z_0 records')


%% Functions

function result = loadSite(folder, patterns, z)
    assert(isfolder(folder), 'Data folder does not exist: %s', folder);
    files = [];
    dates = {};
    % Prefer the first pattern for overlapping dates, matching Ri_g_dist.m.
    for p = 1:numel(patterns)
        candidates = dir(fullfile(folder, patterns{p}));
        for j = 1:numel(candidates)
            dateText = regexp(candidates(j).name, '\d{4}_\d{2}_\d{2}(?=\.mat$)', 'match', 'once');
            assert(~isempty(dateText), 'No date in %s.', candidates(j).name);
            if any(strcmp(dates, dateText)), continue; end
            files = [files; candidates(j)]; %#ok<AGROW>
            dates{end+1} = dateText; %#ok<AGROW>
        end
    end
    assert(~isempty(files), 'No matching MAT files in %s.', folder);
    [~, order] = sort(dates);
    files = files(order);
    daily = cell(numel(files), 1);
    heightLabel = string(z);
    for i = 1:numel(files)
        loaded = load(fullfile(folder, files(i).name), 'output');
        assert(isfield(loaded, 'output'), 'Missing output in %s.', files(i).name);
        out = loaded.output;
        u = readColumn(out, "Ux_" + heightLabel, "", files(i).name);
        v = readColumn(out, "Uy_" + heightLabel, "", files(i).name);
        stress = readColumn(out, heightLabel + "m KinTurbulent_ShearStress_PF [m^2 s^-2]", ...
            "TurbShearStressHeader", files(i).name);
        direction = readColumn(out, heightLabel + "m Direction [deg]", ...
            "spdAndDirHeader", files(i).name);
        % In the UTESpac source inspected for this project, LObukhovHeader
        % swaps Tfw/Tson labels: the Tfw-labeled column holds sonic-based L.
        % Check this assumption if files were produced by a different version.
        L = readColumn(out, heightLabel + "m Obukhov_Length_Tfw [m]", ...
            "LObukhovHeader", files(i).name);
        u.Properties.VariableNames = {'U'};
        v.Properties.VariableNames = {'V'};
        stress.Properties.VariableNames = {'Stress'};
        L.Properties.VariableNames = {'L_m'};
        direction.Properties.VariableNames = {'Direction'};
        data = synchronize(u, v, stress, L, direction, 'union');
        speed = hypot(data.U, data.V); % magnitude of the mean horizontal wind
        stressValue = data.Stress;      % kinematic stress (m^2/s^2)
        stressValue(~isfinite(stressValue) | stressValue < 0) = NaN;
        ustar = sqrt(stressValue);
        L_m = data.L_m;
        daily{i} = timetable(data.Properties.RowTimes, speed, ustar, L_m, data.Direction, ...
            'VariableNames', {'WindSpeed_ms', 'Ustar_ms', 'L_m', 'WindDirection_deg'});
    end
    result = sortrows(vertcat(daily{:}));
    assert(numel(unique(result.Time)) == height(result), ...
        'Duplicate timestamps in %s after loading daily files.', folder);
    fprintf('Loaded %d daily files from %s\n', numel(files), folder);
end

function series = readColumn(out, wanted, requiredHeader, fileName)
    headers = fieldnames(out);
    found = false;
    for j = 1:numel(headers)
        headerField = headers{j};
        if ~endsWith(headerField, 'Header'), continue; end
        if requiredHeader ~= "" && string(headerField) ~= requiredHeader, continue; end
        dataField = extractBefore(string(headerField), strlength(headerField)-5);
        if ~isfield(out, dataField), continue; end
        header = string(out.(headerField)(1,:));
        column = find(strcmpi(strtrim(header), wanted));
        if isempty(column), continue; end
        assert(isscalar(column) && ~found, 'Ambiguous %s in %s.', wanted, fileName);
        matrix = out.(dataField);
        assert(isnumeric(matrix) && size(matrix,2) >= column, ...
            'Invalid %s in %s.', wanted, fileName);
        good = isfinite(matrix(:,1));
        serialTime = matrix(good,1);
        % Allow for end-of-period timestamps just before the half-hour mark.
        rounded = round(serialTime*48)/48;
        assert(all(abs(serialTime-rounded) <= 60/86400), ...
            'Unexpected timestamps for %s in %s.', wanted, fileName);
        time = datetime(rounded, 'ConvertFrom', 'datenum');
        assert(numel(unique(time)) == numel(time), ...
            'Duplicate timestamps for %s in %s.', wanted, fileName);
        series = timetable(time, matrix(good,column));
        found = true;
    end
    assert(found, 'Missing %s in %s.', wanted, fileName);
end

function selected = selectDates(data, startDate, endDate)
    time = data.Properties.RowTimes;
    keep = true(size(time));
    if ~isempty(startDate), keep = keep & time >= dateshift(startDate, 'start', 'day'); end
    if ~isempty(endDate), keep = keep & time < dateshift(endDate, 'start', 'day') + days(1); end
    selected = data(keep,:);
end
