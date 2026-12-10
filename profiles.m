% Each element contains one daily MAT file. The loaded variables are kept in
% data, so their original names, timestamps, and dimensions are preserved.
clc, clear, close all;

% Inclusive UTC calendar dates for all plots; [] leaves that end unbounded.
startDate = datetime(2026,12,1);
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


%% Grab data

TT_heights = [2,5,10,17.5];
PU_heights = [2,5];

% Grab the L data (Tson, 2m)
TT_u = zeros([length(TT_heights),48*length(tallTower)]);
TT_v = zeros([length(TT_heights),48*length(tallTower)]);
TT_w = zeros([length(TT_heights),48*length(tallTower)]);
TT_U = zeros([length(TT_heights),48*length(tallTower)]);
TT_T = zeros([length(TT_heights),48*length(tallTower)]);
TT_theta = zeros([length(TT_heights),48*length(tallTower)]);
popUp_u = zeros([length(PU_heights),48*length(popUp)]);
popUp_v = zeros([length(PU_heights),48*length(popUp)]);
popUp_w = zeros([length(PU_heights),48*length(popUp)]);
popUp_U = zeros([length(PU_heights),48*length(popUp)]);
popUp_T = zeros([length(PU_heights),48*length(popUp)]);
popUp_theta = zeros([length(PU_heights),48*length(popUp)]);
popUp_bat = zeros([length(PU_heights),48*length(popUp)]);

popUpTime = NaT(length(PU_heights),48*length(popUp));
tallTowerTime = NaT(length(TT_heights),48*length(tallTower));

% Grab PU data
for h = 1:length(PU_heights)
    for i = 1:length(popUp)
        % Handle old file style (data recorded before oct 20) 2m
        if isfield(popUp(i).data.output, "PopUp_CSAT3B_20Hz") && h==1
            popUp_u(h,(i-1)*48+1:i*48) = popUp(i).data.output.PopUp_CSAT3B_20Hz(:,3);
            popUp_v(h,(i-1)*48+1:i*48) = popUp(i).data.output.PopUp_CSAT3B_20Hz(:,4);
            popUp_w(h,(i-1)*48+1:i*48) = popUp(i).data.output.PopUp_CSAT3B_20Hz(:,5);
            popUp_T(h,(i-1)*48+1:i*48) = popUp(i).data.output.PopUp_CSAT3B_20Hz(:,6);
        % Grab 5m
        elseif isfield(popUp(i).data.output, "PopUp_CSAT3_20Hz") && h==2
            popUp_u(h,(i-1)*48+1:i*48) = popUp(i).data.output.PopUp_CSAT3_20Hz(:,3);
            popUp_v(h,(i-1)*48+1:i*48) = popUp(i).data.output.PopUp_CSAT3_20Hz(:,4);
            popUp_w(h,(i-1)*48+1:i*48) = popUp(i).data.output.PopUp_CSAT3_20Hz(:,5);
            popUp_T(h,(i-1)*48+1:i*48) = popUp(i).data.output.PopUp_CSAT3_20Hz(:,6);
        % Use new style
        elseif isfield(popUp(i).data.output, "PopUp_CSAT_20Hz") 
            popUp_u(h,(i-1)*48+1:i*48) = popUp(i).data.output.PopUp_CSAT_20Hz(:,4*h-1);
            popUp_v(h,(i-1)*48+1:i*48) = popUp(i).data.output.PopUp_CSAT_20Hz(:,4*h);
            popUp_w(h,(i-1)*48+1:i*48) = popUp(i).data.output.PopUp_CSAT_20Hz(:,4*h+1);
            popUp_T(h,(i-1)*48+1:i*48) = popUp(i).data.output.PopUp_CSAT_20Hz(:,4*h+2);
        end
        
        popUp_U(h,(i-1)*48+1:i*48) = popUp(i).data.output.spdAndDir(:,h*3);
        popUp_theta(h,(i-1)*48+1:i*48) = sqrt(popUp(i).data.output.derivedT(:,2*h));
        popUpTime(h,(i-1)*48+1:i*48) = datetime(popUp(i).data.output.spdAndDir(:,1),"ConvertFrom","datenum");
    end
end

% Grab TT data
for h = 1:length(TT_heights)
    for i = 1:length(tallTower)
        TT_u(h,(i-1)*48+1:i*48) = tallTower(i).data.output.Fast_20Hz(:,h*4-1);
        TT_v(h,(i-1)*48+1:i*48) = tallTower(i).data.output.Fast_20Hz(:,h*4);
        TT_w(h,(i-1)*48+1:i*48) = tallTower(i).data.output.Fast_20Hz(:,h*4+1);
        TT_U(h,(i-1)*48+1:i*48) = tallTower(i).data.output.spdAndDir(:,h*3);
        TT_T(h,(i-1)*48+1:i*48) = tallTower(i).data.output.Fast_20Hz(:,h*4+2);
        TT_theta(h,(i-1)*48+1:i*48) = tallTower(i).data.output.derivedT(:,2*h);

        tallTowerTime(h,(i-1)*48+1:i*48) = datetime(tallTower(i).data.output.Fast_20Hz(:,1),"ConvertFrom","datenum");
    end
end

% Add in slow response T values
% Keep the L1 sensor names and timestamps: their heights need not match the
% sonic heights. Temperatures are in degrees Celsius and humidity is percent.
slowDataDir = '/Users/tomw/Documents/VBUS/LEMSv3/Data/FleetBlock_Data/Processed/__data_L1__';
[popUpSlowTime, popUpSlowT, popUpSlowHumidity] = ...
    loadSlowTemperatures(fullfile(slowDataDir, 'LEMSPU_L1.csv'), 2, startDate, endDate);
[tallTowerSlowTime, tallTowerSlowT, tallTowerSlowHumidity] = ...
    loadSlowTemperatures(fullfile(slowDataDir, 'LEMSTT_L1.csv'), 4, startDate, endDate);

% IQRs
uIQR = quantile(TT_u,[0.25, 0.5, 0.75],2);
vIQR = quantile(TT_v,[0.25, 0.5, 0.75],2);
wIQR = quantile(TT_w,[0.25, 0.5, 0.75],2);
UIQR = quantile(TT_U, [0.25, 0.5, 0.75],2);
TIQR = quantile(TT_T, [0.25, 0.5, 0.75],2);

PU_uIQR = quantile(popUp_u,[0.25, 0.5, 0.75],2);
PU_vIQR = quantile(popUp_v,[0.25, 0.5, 0.75],2);
PU_wIQR = quantile(popUp_w,[0.25, 0.5, 0.75],2);
PU_UIQR = quantile(popUp_U,[0.25, 0.5, 0.75],2);
PU_TIQR = quantile(popUp_T,[0.25, 0.5, 0.75],2);

%Slow resp
TTslowIQR = quantile(tallTowerSlowT, [0.25, 0.5, 0.75],2);
PUslowIQR = quantile(popUpSlowT, [0.25, 0.5, 0.75],2);
% since data are not great for 5m, replace with sonic T-0.6 based on mean
% offset
TTslowIQR(2,:) = TIQR(2,:)-0.6;

%% Plotting

% Tall tower momentum profiles
figure 
hold on
fill([UIQR(:,1);flipud(UIQR(:,3))],[TT_heights,fliplr(TT_heights)]','blue','FaceAlpha',0.3,'HandleVisibility','off')
% fill([uIQR(:,1);flipud(uIQR(:,3))],[TT_heights,fliplr(TT_heights)]',[1 0.5 0],'FaceAlpha',0.3,'HandleVisibility','off')
% fill([vIQR(:,1);flipud(vIQR(:,3))],[TT_heights,fliplr(TT_heights)]','yellow','FaceAlpha',0.3,'HandleVisibility','off')
% fill([wIQR(:,1);flipud(wIQR(:,3))],[TT_heights,fliplr(TT_heights)]',[0.49 0.18 0.56],'FaceAlpha',0.3,'HandleVisibility','off')

plot(UIQR(:,2),TT_heights,'-.')
plot(uIQR(:,2),TT_heights,'-.')
plot(vIQR(:,2),TT_heights,'-.')
plot(wIQR(:,2),TT_heights,'-.')
legend("U","u","v","w")

hold off
xlabel("Wind speed (m/s)")
ylabel("Height (m)")
title("Tall Tower Wind Speed")

% Pop Up momentum profiles
figure
hold on
% Shade by 1st and 3rd quartile and pad with zeros for no-slip
fill([0;0;PU_UIQR(:,1);flipud(PU_UIQR(:,3))],[0,0,PU_heights,fliplr(PU_heights)]','blue','FaceAlpha',0.3,'HandleVisibility','off',"EdgeColor","none")
% fill([0;0;PU_uIQR(:,1);flipud(PU_uIQR(:,3))],[0,0,PU_heights,fliplr(PU_heights)]',[1 0.5 0],'FaceAlpha',0.3,'HandleVisibility','off',"EdgeColor","none")
% fill([0;0;PU_vIQR(:,1);flipud(PU_vIQR(:,3))],[0,0,PU_heights,fliplr(PU_heights)]','yellow','FaceAlpha',0.3,'HandleVisibility','off',"EdgeColor","none")
% fill([0;0;PU_wIQR(:,1);flipud(PU_wIQR(:,3))],[0,0,PU_heights,fliplr(PU_heights)]',[0.49 0.18 0.56],'FaceAlpha',0.3,'HandleVisibility','off',"EdgeColor","none")

plot([0;PU_UIQR(:,2)],[0,PU_heights])
plot([0;PU_uIQR(:,2)],[0,PU_heights])
plot([0;PU_vIQR(:,2)],[0,PU_heights])
plot([0;PU_wIQR(:,2)],[0,PU_heights])

legend("U","u","v","w")

% Tall tower temperature profile
figure
hold on
plot(TIQR(:,2),TT_heights)
plot(TTslowIQR(:,2),TT_heights)
fill([TIQR(:,1);flipud(TIQR(:,3))],[TT_heights,fliplr(TT_heights)]','blue','FaceAlpha',0.3,'HandleVisibility','off')
fill([TTslowIQR(:,1);flipud(TTslowIQR(:,3))],[TT_heights,fliplr(TT_heights)]',[1 0.5 0],'FaceAlpha',0.3,'HandleVisibility','off')
hold off
legend("TT","TT slow")
xlabel("Temperature (C)")
ylabel("Height (m)")
title("Tall Tower Median Temperature")



%% Loading functions

function [time, slowT, humidity] = loadSlowTemperatures(fileName, sensorCount, startDate, endDate)
% Read the header explicitly: its leading # can be detected as a comment.
fid = fopen(fileName, 'r');
assert(fid ~= -1, 'Cannot open %s.', fileName);
cleanup = onCleanup(@() fclose(fid));
header = fgetl(fid);
assert(ischar(header), 'Empty CSV file: %s.', fileName);
names = strtrim(strsplit(header, ','));
assert(strcmp(names{1}, '#timestamp'), 'Unexpected timestamp header in %s.', fileName);
sensorNames = cell(1, 2*sensorCount);
for n = 0:sensorCount-1
    sensorNames{2*n+1} = sprintf('SHT%d_Amb_C', n);
    sensorNames{2*n+2} = sprintf('SHT%d_Hum_Pct', n);
end
present = sensorNames(ismember(sensorNames, names));
opts = delimitedTextImportOptions('NumVariables', numel(names));
opts.VariableNamingRule = 'preserve';
opts.VariableNames = names;
opts.VariableTypes = [{'string'}, repmat({'double'}, 1, numel(names)-1)];
opts.DataLines = [2 Inf];
opts.Delimiter = ',';
opts.SelectedVariableNames = [{'#timestamp'}, present];
temperatures = readtable(fileName, opts);
for k = 1:numel(sensorNames)
    if ~ismember(sensorNames{k}, present)
        temperatures.(sensorNames{k}) = nan(height(temperatures), 1);
    end
end
temperatures = temperatures(:, [{'#timestamp'}, sensorNames]);
time = datetime(temperatures.('#timestamp'), ...
    'InputFormat', 'yyyy-MM-dd HH:mm:ssXXX', 'TimeZone', 'UTC');
% The other timestamps and date bounds in this script represent UTC without
% an attached time zone.
time.TimeZone = '';
keep = inDateRange(time, startDate, endDate);
time = time(keep);
slowT = temperatures{keep, sensorNames(1:2:end)}';
humidity = temperatures{keep, sensorNames(2:2:end)}';
end

function keep = inDateRange(time, startDate, endDate)
keep = true(size(time));
if ~isempty(startDate), keep = keep & time >= startDate; end
if ~isempty(endDate), keep = keep & time < endDate + days(1); end
end

function [utcHour, medians] = medianUtcCycle(time, values)
bin = floor((hour(time)*60 + minute(time))/30) + 1;
utcHour = (0:47)'/2;
values(~isfinite(values)) = NaN;
medians = nan(48, size(values,2));
for k = 1:48
    medians(k,:) = median(values(bin == k,:), 1, 'omitnan');
end
end

function dailyData = loadDailyFiles(folder, pattern)
if ~isfolder(folder)
    error('Data folder does not exist: %s', folder);
end

% First pattern takes priority when two files share a date.
if ischar(pattern) || isstring(pattern), pattern = cellstr(pattern); end
files = [];
seenDates = {};
for p = 1:numel(pattern)
    candidates = dir(fullfile(folder, pattern{p}));
    for j = 1:numel(candidates)
        dateText = regexp(candidates(j).name, '\d{4}_\d{2}_\d{2}(?=\.mat$)', 'match', 'once');
        assert(~isempty(dateText), 'Cannot find a date in %s.', candidates(j).name);
        if any(strcmp(seenDates, dateText)), continue; end
        files = [files; candidates(j)]; %#ok<AGROW>
        seenDates{end+1} = dateText; %#ok<AGROW>
    end
end
if isempty(files)
    error('No matching files found in %s', folder);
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
end
