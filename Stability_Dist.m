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

popUpTime = datetime.empty(0,1);

for i = 1:length(popUp)
    popUpL_2m(:,i) = popUp(i).data.output.LObukhov(:,2);
    popUpL_5m(:,i) = popUp(i).data.output.LObukhov(:,4);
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
tallTowerTime = datetime.empty(0,1);

for i = 1:length(tallTower)
    tallTowerL_2m(:,i) = tallTower(i).data.output.LObukhov(:,2);
    tallTowerL_5m(:,i) = tallTower(i).data.output.LObukhov(:,4);
    tallTowerL_10m(:,i) = tallTower(i).data.output.LObukhov(:,6);
    tallTowerL_18m(:,i) = tallTower(i).data.output.LObukhov(:,8);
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
tallTowerKeep = inDateRange(tallTowerTime, startDate, endDate);
tallTowerTime = tallTowerTime(tallTowerKeep);
tallTowerL_2m = tallTowerL_2m(tallTowerKeep);
tallTowerL_5m = tallTowerL_5m(tallTowerKeep);
tallTowerL_10m = tallTowerL_10m(tallTowerKeep);
tallTowerL_18m = tallTowerL_18m(tallTowerKeep);
assert(~isempty(popUpTime) && ~isempty(tallTowerTime), ...
    'Both sites must have timestamps in the selected date range.');

%% Median 24-hour cycle of z/L in 30-minute UTC bins
[utcHour, tallTowerMedian] = medianUtcCycle(tallTowerTime, ...
    [tallTowerL_2m, tallTowerL_5m, ...
     tallTowerL_10m, tallTowerL_18m]);
[~, popUpMedian] = medianUtcCycle(popUpTime, ...
    [popUpL_2m, popUpL_5m]);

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

% Plot PU
bins = linspace(-10,10,500);
[f, xi] = ksdensity(2./popUpL_2m,bins);

figure;
plot(xi,f);
hold on
ksdensity(5./popUpL_2m,bins)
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

%%  Compute and Print statistics

% PU Stats
fprintf("PU 2m Median: %.3e, Skew: %.3f, Kurtosis: %.3f, std: %.3f\n", median(2./popUpL_2m,"omitnan"), skewness(2./popUpL_2m),kurtosis(2./popUpL_2m), std(2./popUpL_2m));
fprintf("PU 5m Median: %.3e, Skew: %.3f, Kurtosis: %.3f\n\n", median(5./popUpL_5m,"omitnan"), skewness(5./popUpL_5m),kurtosis(5./popUpL_5m));


% TT Stats
fprintf("TT 2m Median: %.3e, Skew: %.3f, Kurtosis: %.3f\n", median(2./tallTowerL_2m,"omitnan"), skewness(2./tallTowerL_2m),kurtosis(2./tallTowerL_2m));
fprintf("TT 5m Median: %.3e, Skew: %.3f, Kurtosis: %.3f\n", median(2./tallTowerL_5m,"omitnan"), skewness(2./tallTowerL_5m),kurtosis(2./tallTowerL_5m));
fprintf("TT 10m Median: %.3e, Skew: %.3f, Kurtosis: %.3f\n", median(2./tallTowerL_10m,"omitnan"), skewness(2./tallTowerL_10m),kurtosis(2./tallTowerL_10m));
fprintf("TT 17.5m Median: %.3e, Skew: %.3f, Kurtosis: %.3f\n\n", median(2./tallTowerL_18m,"omitnan"), skewness(2./tallTowerL_18m),kurtosis(2./tallTowerL_18m));

%figure
%histogram(10./tallTowerL_10m,'Normalization','pdf','NumBins',1000)

%% Data Loader


