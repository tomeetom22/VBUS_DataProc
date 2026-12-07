%% Import 30-minute data for Richardson number analysis
% Each element contains one daily MAT file. The loaded variables are kept in
% data, so their original names, timestamps, and dimensions are preserved.
clc, clear, close all;

tallTowerDir = '/Users/tomw/Documents/VBUS/LEMSv3/Data/FleetBlock_Data/TallTower/siteTallTower/output30';
popUpDir = '/Users/tomw/Documents/VBUS/LEMSv3/Data/FleetBlock_Data/PopUp/sitePopUp/output30';

tallTower = loadDailyFiles(tallTowerDir, 'TallTowerConverted_30minAvg_LPF_LinDet_*.mat');
popUp = loadDailyFiles(popUpDir, 'PopUp_30minAvg_LPF_LinDet_*.mat');


%% Gradient Richardson number (finite differences between adjacent heights)
% Ri_g = (g/theta_v) * (dtheta_v/dz) / ((du/dz)^2 + (dv/dz)^2).
% Approximate virtual potential temperature using sonic temperature in C:
% theta_v(z) ~= T_sonic(z) + 273.15 + g*z/cp. This hydrostatic,
% dry-adiabatic correction is referenced to the ground; it neglects the
% pressure-dependent scale factor and sonic humidity effects. Ux and Uy
% must be in a common horizontal coordinate system at every height.
% Each table row is a 30-minute timestamp; columns are height intervals.
% Exactly zero shear and missing inputs produce NaN; small nonzero shear
% can produce large values, so inspect shear before applying a threshold.
g = 9.81;            % m/s^2
cp = 1004;           % J/(kg K)
[tallTowerRi, tallTowerShear2] = computeLayerRi(tallTower, [2 5 10 17.5], g, cp);
[popUpRi, popUpShear2] = computeLayerRi(popUp, [2 5], g, cp);

%% Plotting

bins = linspace(-20,30,1000);
figure
hold on
ksdensity(tallTowerRi.Ri_2_to_5,bins)
ksdensity(tallTowerRi.Ri_5_to_10,bins)
ksdensity(tallTowerRi.Ri_10_to_17p5,bins)
legend("Ri_g 2m-5m", "Ri_g 5m-10m", "Ri_g 10m-17.5m")
hold off
grid on
xlabel('Ri_g')
ylabel('Density')
title("Tall Tower Ri_g")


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

%% Data Loader

function dailyData = loadDailyFiles(folder, pattern)
    if ~isfolder(folder)
        error('Data folder does not exist: %s', folder);
    end

    files = dir(fullfile(folder, pattern));
    if isempty(files)
        error('No files matching %s found in %s', pattern, folder);
    end
    [~, order] = sort({files.name});
    files = files(order);

    dailyData = struct('fileName', cell(numel(files), 1), ...
                       'data', cell(numel(files), 1));
    for i = 1:numel(files)
        dailyData(i).fileName = files(i).name;
        dailyData(i).data = load(fullfile(folder, files(i).name));
    end
    fprintf('Loaded %d files from %s\n', numel(files), folder);
end

function [riTable, shearTable] = computeLayerRi(dailyData, heights, g, cp)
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
                wanted = prefix + string(heights(h));
                names{k} = sprintf('v%d', k);
                found = 0;
                for f = 1:numel(allFields)
                    field = allFields{f};
                    if ~endsWith(field, 'Header'), continue; end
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
        layerNames = cell(1, numel(heights)-1);
        ri = nan(n, numel(layerNames));
        shear2 = ri;
        for h = 1:numel(layerNames)
            lower = 3*(h-1);
            upper = 3*h;
            dz = heights(h+1) - heights(h);
            u1 = aligned{:, lower+1}; v1 = aligned{:, lower+2};
            u2 = aligned{:, upper+1}; v2 = aligned{:, upper+2};
            theta1 = aligned{:, lower+3} + 273.15 + g*heights(h)/cp;
            theta2 = aligned{:, upper+3} + 273.15 + g*heights(h+1)/cp;
            thetaMean = (theta1 + theta2)/2;
            shear2(:,h) = ((u2-u1)/dz).^2 + ((v2-v1)/dz).^2;
            ri(:,h) = (g./thetaMean).*((theta2-theta1)/dz)./shear2(:,h);
            ri(~isfinite(ri(:,h)) | thetaMean <= 0 | shear2(:,h) == 0, h) = NaN;
            layerNames{h} = sprintf('Ri_%s_to_%s', ...
                strrep(num2str(heights(h)), '.', 'p'), ...
                strrep(num2str(heights(h+1)), '.', 'p'));
        end
        dailyTables{d} = struct('Time', aligned.Properties.RowTimes, ...
            'Ri', ri, 'Shear2', shear2);
    end
    times = vertcat(dailyTables{:});
    allTime = vertcat(times.Time);
    allRi = vertcat(times.Ri);
    allShear = vertcat(times.Shear2);
    [allTime, order] = sort(allTime);
    riTable = array2timetable(allRi(order,:), 'RowTimes', allTime, 'VariableNames', layerNames);
    shearTable = array2timetable(allShear(order,:), 'RowTimes', allTime, 'VariableNames', layerNames);
end
