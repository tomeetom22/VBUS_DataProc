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

TT_heights = [2,5,10,17.5];
PU_heights = [2,5];

% Grab the L data (Tson, 2m)
popUp_sigmau = zeros([length(PU_heights),48*length(popUp)]);
popUp_sigmaw = zeros([length(PU_heights),48*length(popUp)]);
popUp_sigmaT = zeros([length(PU_heights),48*length(popUp)]);
popUp_ustar = zeros([length(PU_heights),48*length(popUp)]);
popUp_Tstar = zeros([length(PU_heights),48*length(popUp)]);
popUp_heatFlux = zeros([length(PU_heights),48*length(popUp)]);
popUp_wstar = zeros([length(PU_heights),48*length(popUp)]);
popUp_zL = zeros([length(PU_heights),48*length(popUp)]);

popUpTime = NaT(length(PU_heights),48*length(popUp));

for h = 1:length(PU_heights)
    for i = 1:length(popUp)
        % Use the planar-fit along-wind component for the mean-wind direction.
        popUp_sigmau(h,(i-1)*48+1:i*48) = popUp(i).data.output.sigma(:,h*8-3);
        popUp_sigmaw(h,(i-1)*48+1:i*48) = popUp(i).data.output.sigma(:,h*8-4);
        popUp_sigmaT(h,(i-1)*48+1:i*48) = popUp(i).data.output.sigma(:,h*8);
        % TurbShearStress is u_*^2, as for the Tall Tower data below.
        popUp_ustar(h,(i-1)*48+1:i*48) = sqrt(popUp(i).data.output.TurbShearStress(:,2*h));
        popUp_heatFlux(h,(i-1)*48+1:i*48) = popUp(i).data.output.Hflux(:,6*h-2);
        popUp_Tstar(h,(i-1)*48+1:i*48) = ...
            -popUp_heatFlux(h,(i-1)*48+1:i*48)./popUp_ustar(h,(i-1)*48+1:i*48);
        popUp_zL(h,(i-1)*48+1:i*48) = PU_heights(h)./popUp(i).data.output.LObukhov(:,2*h);
        popUpTime(h,(i-1)*48+1:i*48) = datetime(popUp(i).data.output.sigma(:,1),"ConvertFrom","datenum");
    end
end

% Grab the sigma data from TT (Tson, 2m)
tallTower_sigmau = zeros([length(TT_heights),48*length(tallTower)]);
tallTower_sigmaw = zeros([length(TT_heights),48*length(tallTower)]);
tallTower_sigmaT = zeros([length(TT_heights),48*length(tallTower)]);
tallTower_ustar = zeros([length(TT_heights),48*length(tallTower)]);
tallTower_wstar = zeros([length(TT_heights),48*length(tallTower)]);
tallTower_Tstar = zeros([length(TT_heights),48*length(tallTower)]);
tallTower_heatFlux = zeros([length(TT_heights),48*length(tallTower)]);
tallTower_zL = zeros([length(TT_heights),48*length(tallTower)]);

tallTowerTime = NaT(length(TT_heights),48*length(tallTower));

for h = 1:length(TT_heights)
    for i = 1:length(tallTower)
        tallTower_sigmau(h,(i-1)*48+1:i*48) = tallTower(i).data.output.sigma(:,h*8-3);
        tallTower_sigmaw(h,(i-1)*48+1:i*48) = tallTower(i).data.output.sigma(:,h*8-4);
        tallTower_sigmaT(h,(i-1)*48+1:i*48) = tallTower(i).data.output.sigma(:,h*8);
        tallTower_ustar(h,(i-1)*48+1:i*48) = sqrt(tallTower(i).data.output.TurbShearStress(:,2*h));
        tallTower_heatFlux(h,(i-1)*48+1:i*48) = tallTower(i).data.output.Hflux(:,6*h-2);
        tallTower_Tstar(h,(i-1)*48+1:i*48) = ...
            -tallTower_heatFlux(h,(i-1)*48+1:i*48)./tallTower_ustar(h,(i-1)*48+1:i*48);
        tallTower_zL(h,(i-1)*48+1:i*48) = TT_heights(h)./tallTower(i).data.output.LObukhov(:,2*h);
        
        tallTowerTime(h,(i-1)*48+1:i*48) = datetime(tallTower(i).data.output.sigma(:,1),"ConvertFrom","datenum");
    end
end

% Free up some memory
% clear popUp, clear tallTower

% Compute relevant vars
TT_dimless_u = tallTower_sigmau./tallTower_ustar;
PU_dimless_u = popUp_sigmau./popUp_ustar;

good_TT = TT_dimless_u < 1e6;
good_PU = PU_dimless_u < 1e6;

maskTT = good_TT & isfinite(TT_dimless_u) & isfinite(tallTower_zL);
maskPU = good_PU & isfinite(PU_dimless_u) & isfinite(popUp_zL);

%% Plotting

figure
hold on
for h = 1:length(TT_heights)
    plot(tallTower_zL(h,maskTT(h,:)), TT_dimless_u(h,maskTT(h,:)), '.', 'MarkerSize', 8);
end
for h=1:length(PU_heights)
    plot(popUp_zL(h,maskPU(h,:)), PU_dimless_u(h,maskPU(h,:)), '.', 'MarkerSize', 8);
end
% Panofsky and Dutton reference as presented by Stiperski et al. (2019),
% Eq. 9: sigma_u/u_* = 2.55 (1 + 3 |z/L|)^(1/3).
% Show the reference over -10 <= z/L <= 10; points are not filtered.
zetaRef = [-fliplr(logspace(-4, 2, 300)), 0, logspace(-4, 2, 300)];
sigmaURef = 2.55 * (1 + 3*abs(zetaRef)).^(1/3);
plot(zetaRef, sigmaURef, 'r--', 'LineWidth', 2);
yscale('log')
symlog(gca, 'x',-2);
xlabel('z/L')
ylabel('\sigma_u/u_*')
grid on
legend("TT 2m","TT 5m","TT 10m","TT 17.5m", "PU 2m", "PU 5m", "Theory")

hold off

% Vertical velocity standard deviation normalized by friction velocity.
TT_dimless_w = tallTower_sigmaw ./ tallTower_ustar;
PU_dimless_w = popUp_sigmaw ./ popUp_ustar;
maskTTw = isfinite(TT_dimless_w) & TT_dimless_w > 0 & TT_dimless_w < 1e6 & isfinite(tallTower_zL);
maskPUw = isfinite(PU_dimless_w) & PU_dimless_w > 0 & PU_dimless_w < 1e6 & isfinite(popUp_zL);

figure
hold on
for h = 1:length(TT_heights)
    plot(tallTower_zL(h,maskTTw(h,:)), TT_dimless_w(h,maskTTw(h,:)), '.', 'MarkerSize', 8);
end
for h = 1:length(PU_heights)
    plot(popUp_zL(h,maskPUw(h,:)), PU_dimless_w(h,maskPUw(h,:)), '.', 'MarkerSize', 8);
end
% Panofsky and Dutton reference, as presented by Stiperski et al. (2019), Eq. 8.
sigmaWRef = 1.25 * (1 + 3*abs(zetaRef)).^(1/3);
plot(zetaRef, sigmaWRef, 'r--', 'LineWidth', 2);
yscale('log')
ylim([1e-1,1e2])
symlog(gca, 'x', -2);
xlabel('z/L')
ylabel('\sigma_w/u_*')
grid on
legend("TT 2m","TT 5m","TT 10m","TT 17.5m", "PU 2m", "PU 5m", "Theory")
hold off

% Sonic-temperature standard deviation normalized by the temperature scale,
% t_* = -w'T'/u_*. Keep the sign of t_* to distinguish stable and unstable
% conditions.
TT_dimless_T = tallTower_sigmaT ./ tallTower_Tstar;
PU_dimless_T = popUp_sigmaT ./ popUp_Tstar;
maskTTT = isfinite(TT_dimless_T) & abs(TT_dimless_T) < 1e6 & isfinite(tallTower_zL);
maskPUT = isfinite(PU_dimless_T) & abs(PU_dimless_T) < 1e6 & isfinite(popUp_zL);

figure
hold on
for h = 1:length(TT_heights)
    plot(tallTower_zL(h,maskTTT(h,:)), TT_dimless_T(h,maskTTT(h,:)), '.', 'MarkerSize', 8);
end
for h = 1:length(PU_heights)
    plot(popUp_zL(h,maskPUT(h,:)), PU_dimless_T(h,maskPUT(h,:)), '.', 'MarkerSize', 8);
end
% Free-convection reference: Stiperski et al and Sfyri et al.
zetaTempRefx = cat(2,-flip(logspace(-4, 2, 300)),logspace(-4, 2, 300));
zetaTempRef = zeros(size(zetaTempRefx));
zetaTempRef(1:300) = 1.95.*(0.05-zetaTempRefx(1:300)).^(1/3);
% zetaTempRef(301:400) = 1.67 - 0.016.*(zetaTempRefx(301:400));
zetaTempRef(301:600) = 2 + 6.7e-4 .* zetaTempRefx(301:600).^(-1.42);

plot(zetaTempRefx, zetaTempRef, 'r--');
xlim([-1e2,1e2]);
symlog(gca, 'x', -2);
ylim([-200,200])
xlabel('z/L')
ylabel('\sigma_T/t_*')
grid on
legend("TT 2m","TT 5m","TT 10m","TT 17.5m", "PU 2m", "PU 5m", "Free-convection theory")
hold off

figure
hold on
plot(tallTower_zL(1,:),tallTower_Tstar(1,:),'.')
ylim([-1,1])
plot(tallTower_zL(1,:),tallTower_heatFlux(1,:),'.')
xlabel("z/L")
legend("T_*", "Kinematic heat flux")

hold off

figure
plot(tallTower_zL(1,:),tallTower_sigmaT(1,:),'.')
xlabel("z/L")
ylabel("\sigma_T")

%% Loading functions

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
