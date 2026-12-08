% Figure 2: Equatorial Pacific SST anomaly structure during CP and EP La Niña
% events as well as their difference
%
% This script generates Figure 2 from:
% "Characteristics and impacts of La Niña diversity on Pacific
% teleconnections" by Freund et al.
%
% The figure shows zonal SST anomaly (SSTa) profiles averaged over
% 10°S–10°N for:
%   - Central Pacific (CP) La Niña events   (left column)
%   - Eastern Pacific (EP) La Niña events   (middle column)
%   - CP minus EP differences               (right column)
%
% SSTa profiles are calculated for (rows):
%   - SON
%   - DJF
%   - MAM(+1)
%
% Three observational SST datasets are used:
%   - HadISST (blue)
%   - ERSST   (red)
%   - COBE    (yellow)
%
% Shading indicates the event-to-event range across individual
% La Niña events.
%
% -------------------------------------------------------------------------
% INPUT FILES (MATLAB .mat, in the working directory)
%   - ERSST_1854_2023.mat   : lat, lon, sst  (monthly, from Jan 1854)
%   - COBE_1891_2023.mat    : lat, lon, sst  (monthly, Jan 1891 - Jun 2023)
%   - HadISST_1870_2023.mat : SST_resized    ([360 x 180 x 12 months x years], from 1870)
%
% EXTERNAL FUNCTIONS
%   - recenter, detrend3     (Climate Data Toolbox for MATLAB)
%   - plot_ts_patch, hline, rgb
%   - nanmean                (Statistics and Machine Learning Toolbox)
% -------------------------------------------------------------------------


%% ============================ SETTINGS ===================================

years      = (1900:2023)';   % years used for the composites
base_years = 1981:2010;      % climatology base period

% La Niña years, labelled by the year of Jan/Feb (e.g. 2021 = DJF 2020/21).
% Mixed events (the three datasets disagree on CP vs EP, e.g. 2 of 3 say CP:
% 1909 1911 1917 1918 1923 1950 1996) are not used in this figure.
yr_CP = [1904;1910;1925;1934;1939;1943;1951;1955;1956;1965;1971;1972;1974;1975;1976;1985;1989;1999;2000;2001;2008;2011;2012;2021;2023];
yr_EP = [1907;1963;1968;2018;2022];

dataset_names = {'HadISST', 'ERSST', 'COBE'};
n_datasets = numel(dataset_names);

% Equatorial Pacific band on the 1-degree HadISST grid
% (longitude index 1 = 179.5°W; latitude index 1 = 89.5°N)
slice_lon = [301:360, 1:90];   % 120°E -> dateline -> 90°W  (150 points)
slice_lat = 80:101;            % ~10°N to 10°S


%% ===================== LOAD AND REGRID SST DATASETS ======================
% All datasets end up as [360 lon x 180 lat x 12 months x years] on the
% HadISST grid, covering 1900-2023.

% 1) ERSST: regrid, then keep the first 170 complete years (1854-2023)
ersst = load('ERSST_1854_2023.mat', 'lat', 'lon', 'sst');
ERSST_monthly = regrid_to_hadisst(ersst.lat, ersst.lon, ersst.sst);
ERSST_resized = reshape(ERSST_monthly(:,:,1:2040), [360 180 12 170]);   % 1854-2023
clear ersst ERSST_monthly

% 2) COBE: regrid; 132 complete years (1891-2022) plus Jan-Jun 2023
cobe = load('COBE_1891_2023.mat', 'lat', 'lon', 'sst');
COBE_monthly = regrid_to_hadisst(cobe.lat, cobe.lon, cobe.sst);
COBE_resized = reshape(COBE_monthly(:,:,1:1584), [360 180 12 132]);     % 1891-2022
COBE_resized(:,:,:,133) = NaN;                                          % 2023 ...
COBE_resized(:,:,1:6,133) = COBE_monthly(:,:,1585:1590);                % ... Jan-Jun only
clear cobe COBE_monthly

% 3) HadISST: already on the target grid
hadisst = load('HadISST_1870_2023.mat', 'SST_resized');
HadISST_resized = hadisst.SST_resized;                                  % 1870-2023
clear hadisst

% Keep 1900-2023
sst_by_dataset = { ...
    HadISST_resized(:,:,:,31:154), ...   % 1870 + 30 = 1900
    ERSST_resized(:,:,:,47:170), ...     % 1854 + 46 = 1900
    COBE_resized(:,:,:,10:133)};         % 1891 +  9 = 1900
clear HadISST_resized ERSST_resized COBE_resized


%% =============== SEASONAL ANOMALIES AND EVENT COMPOSITES =================

base_idx = find(ismember(years, base_years));
[~, CP_idx] = ismember(yr_CP, years);
[~, EP_idx] = ismember(yr_EP, years);

% composites{d, 1} / composites{d, 2}: CP / EP events for dataset d,
% each [360 x 180 x n_events x 6 seasons]
composites = cell(n_datasets, 2);
for d = 1:n_datasets
    anomalies = seasonal_detrended_anomalies(sst_by_dataset{d}, base_idx);
    composites{d, 1} = anomalies(:,:,CP_idx,:);
    composites{d, 2} = anomalies(:,:,EP_idx,:);
end
clear anomalies


%% ================= EQUATORIAL PROFILES FOR EACH PANEL ====================
% Seasons in the anomaly arrays: 1 MAM, 2 JJA, 3 SON, 4 DJF, 5 MAM+, 6 JJA+.
% The figure rows are SON, DJF and MAM+.
season_idx    = [3 4 5];
season_labels = {'SON', 'DJF', 'MAM+'};
n_rows = numel(season_idx);

% profiles{row}:       [150 lon x 9]; column = dataset + 3*(type-1),
%                      type 1 = CP, 2 = EP, 3 = CP - EP
% event_profiles{row}: {1 x 6} (CP and EP columns only); each
%                      [150 lon x n_events], one profile per event
profiles       = cell(1, n_rows);
event_profiles = cell(1, n_rows);

for row = 1:n_rows
    season = season_idx(row);
    SSTa_slice     = zeros(length(slice_lon), length(slice_lat), 9);
    SSTa_slice_all = cell(1, 9);

    for d = 1:n_datasets
        CP_mean = squeeze(nanmean(composites{d, 1}, 3));
        EP_mean = squeeze(nanmean(composites{d, 2}, 3));

        % CP and EP composites, and the individual events
        for type = 1:2
            col = d + 3*(type-1);
            event_mean = squeeze(nanmean(composites{d, type}, 3));
            SSTa_slice(:,:,col) = event_mean(slice_lon, slice_lat, season);
            SSTa_slice_all{col} = squeeze(nanmean(composites{d, type}(slice_lon, slice_lat, :, season), 2));
        end

        % CP minus EP
        CP_minus_EP = CP_mean - EP_mean;
        SSTa_slice(:,:,d+6) = CP_minus_EP(slice_lon, slice_lat, season);
    end

    profiles{row}       = squeeze(nanmean(SSTa_slice, 2));   % average over latitude
    event_profiles{row} = SSTa_slice_all;
end


%% ================================ PLOT ===================================

figure('pos', [10 10 1200 600])

xlabelstr = 'Longitude (^{\circ})';
column_titles = {'CP La Niña', 'EP La Niña', 'CP-EP'};

% Line colours (thin and thick), and shading colour/transparency, per dataset
thin_colors   = {'b', 'r', 'k'};
thick_colors  = {'b', 'r', 'y'};
shade_colors  = {rgb('light blue'), rgb('light pink'), rgb('light yellow')};
shade_alphas  = [0.7 0.6 0.4];

axs = gobjects(n_rows, 3);

% Panels are drawn column by column (CP: SON, DJF, MAM+; then EP; then CP-EP).
for plot_num = 1:9
    col = ceil(plot_num / 3);          % 1 = CP, 2 = EP, 3 = CP - EP
    row = plot_num - 3*(col - 1);      % 1 = SON, 2 = DJF, 3 = MAM+

    % ERSST (dataset 2) has no data at the dateline; fill the gap
    SSTa_slice = profiles{row};
    ersst_col = 2 + 3*(col-1);
    SSTa_slice(:, ersst_col) = fill_dateline_gap(SSTa_slice(:, ersst_col));

    % The first line is drawn before `hold on` so that the axes get MATLAB's
    % default styling for a fresh plot.
    axs(row, col) = subplot(3, 3, plot_num);

    % Thin lines, event-range shading and the zero line
    for d = 1:n_datasets
        event_index = d + 3*(col-1);
        plot(SSTa_slice(:, event_index), 'color', thin_colors{d}, 'LineWidth', 1.5);

        xticks([0 30 60 90 120 150])
        xticklabels([])

        if col <= 2
            % Range across individual events (max to min at each longitude)
            All_ENSO = event_profiles{row}{event_index};
            bounds_positive = fill_dateline_gap(max(All_ENSO, [], 2));
            bounds_negative = fill_dateline_gap(min(All_ENSO, [], 2));

            hold on
            pol = plot_ts_patch(1:150, bounds_positive, bounds_negative, shade_colors{d});
            pol.FaceAlpha = shade_alphas(d);
        end

        hold on
        hline(0, '--');
        hold on
    end

    % Thick lines on top (these are the ones in the legend)
    line_handles = gobjects(1, n_datasets);
    for d = 1:n_datasets
        event_index = d + 3*(col-1);
        line_handles(d) = plot(SSTa_slice(:, event_index), 'color', thick_colors{d}, 'LineWidth', 2);
    end

    if col == 3
        ylim([-1 0.5])
    else
        ylim([-2 1])
    end

    if plot_num == 9
        lgd = legend(line_handles, dataset_names{:}, 'Location', 'southeast');
        lgd.FontSize = 12;
        lgd.Position = [0.88 0.13 0.1 0.05];
    end

    % Axis labels and titles: y label on the left column, titles on the top
    % row, x label under the middle column
    if col == 1
        ylabel('^{\circ}C', 'FontSize', 12)
    else
        yticklabels([])
    end

    if row == 1
        title(column_titles{col}, 'FontSize', 14, 'FontWeight', 'bold')
    end

    if plot_num == 6
        xlabel(xlabelstr, 'FontSize', 14)
    end

    % Longitude labels only on the bottom row (the last label is left blank
    % on the first two columns so neighbouring panels don't collide)
    xticklabels([])
    if plot_num == 3 || plot_num == 6
        xticklabels({'120^{\circ} E','150^{\circ} E','180^{\circ} E','150^{\circ} W','120^{\circ} W','             '})
    elseif plot_num == 9
        xticklabels({'120^{\circ} E','150^{\circ} E','180^{\circ} E','150^{\circ} W','120^{\circ} W','90^{\circ} W'})
    end
end


%% ========================== LAYOUT AND LABELS ============================

panel_x = [0.09 0.39 0.69];   % CP, EP, CP-EP columns
panel_y = [0.70 0.40 0.10];   % SON, DJF, MAM+ rows
for row = 1:n_rows
    for col = 1:3
        set(axs(row, col), 'Position', [panel_x(col) panel_y(row) 0.28 0.25]);
    end
end

% Season labels on the left
season_label_y = [.86 .57 .28];
for row = 1:n_rows
    annotation('textarrow', [.04 season_label_y(row)], [season_label_y(row) season_label_y(row)], ...
        'String', season_labels{row}, 'HeadStyle', 'none', 'LineStyle', 'none', ...
        'FontSize', 16, 'FontWeight', 'bold', 'TextRotation', 90);
end

% Panel letters a-i, row by row
panel_letters = {'a','b','c'; 'd','e','f'; 'g','h','i'};
letter_y = [.8 .5 .2];
for row = 1:n_rows
    for col = 1:3
        annotation('textbox', [panel_x(col) letter_y(row) .1 .2], 'String', panel_letters{row, col}, ...
            'FontSize', 12, 'FontWeight', 'bold', 'EdgeColor', 'none')
    end
end


%% ============================== SAVE =====================================

print('Fig_2_SSTa_profiles_La_Nina_CP_EP_diff', '-r300', '-dpng')


%% ============================================================================
%                                LOCAL FUNCTIONS
%% ============================================================================

function sst_regridded = regrid_to_hadisst(lat, lon, sst)
% Recentre a [lon x lat x time] SST field on -180..180 longitudes and
% linearly interpolate every time step onto the 1-degree HadISST grid
% (lon -179.5:179.5, lat 89.5:-89.5).
    [Lat, Lon] = meshgrid(lat, lon);
    [lat_new, lon_new, sst_recentered] = recenter(Lat, Lon, sst);

    lon1 = (-179.5:1:179.5)';
    lat1 = flipud((-89.5:1:89.5)');
    [Lat1, Lon1] = meshgrid(lat1, lon1);

    n = length(sst_recentered);   % number of time steps (the longest dimension)
    sst_regridded = zeros(360, 180, n);
    for i = 1:n
        sst_regridded(:,:,i) = interp2(lat_new, lon_new, sst_recentered(:,:,i), Lat1, Lon1);
    end
end

function input_SST = seasonal_detrended_anomalies(SST, base_idx)
% SST is [lon x lat x 12 months x years]. Returns detrended seasonal
% anomalies [lon x lat x years x 6 seasons].
%
% Each "year" k runs from March of year k-1 to August of year k, so that a
% La Niña labelled k has its DJF peak (Dec k-1, Jan-Feb k) in the middle.
% Seasons: 1 MAM, 2 JJA, 3 SON, 4 DJF (all starting in year k-1),
%          5 MAM+, 6 JJA+ (year k). The first year has no Mar-Dec and is NaN.
    length_years = size(SST, 4);

    % Months 1-10: Mar-Dec of the previous year; months 11-18: Jan-Aug of this year
    SST_Year = SST(:,:,3:12,:);
    SST_Year(:,:,:,2:length_years) = SST_Year(:,:,:,1:length_years-1);
    SST_Year(:,:,:,1) = NaN;
    SST_Year(:,:,11:18,:) = SST(:,:,1:8,:);

    % Three-month seasonal means -> [lon x lat x years x 6]
    SST_Seasons = squeeze(nanmean(SST_Year(:,:,1:3,:),3));            % MAM
    SST_Seasons(:,:,:,2) = squeeze(nanmean(SST_Year(:,:,4:6,:),3));   % JJA
    SST_Seasons(:,:,:,3) = squeeze(nanmean(SST_Year(:,:,7:9,:),3));   % SON
    SST_Seasons(:,:,:,4) = squeeze(nanmean(SST_Year(:,:,10:12,:),3)); % DJF
    SST_Seasons(:,:,:,5) = squeeze(nanmean(SST_Year(:,:,13:15,:),3)); % MAM+
    SST_Seasons(:,:,:,6) = squeeze(nanmean(SST_Year(:,:,16:18,:),3)); % JJA+

    % Anomalies relative to the base-period climatology of each season
    SST_Seasons_clim = squeeze(nanmean(SST_Seasons(:,:,base_idx,:),3));
    n_seasons = size(SST_Seasons, 4);
    SST_Seasons_anomaly = zeros(size(SST_Seasons));
    for s = 1:n_seasons
        SST_Seasons_anomaly(:,:,:,s) = SST_Seasons(:,:,:,s) - SST_Seasons_clim(:,:,s);
    end

    % Remove the linear trend at each grid point, season by season
    input_SST = zeros(size(SST_Seasons_anomaly));
    for s = 1:n_seasons
        input_SST(:,:,:,s) = detrend3(SST_Seasons_anomaly(:,:,:,s), 'omitnan');
    end
end

function x = fill_dateline_gap(x)
% Fill points 61-62 of a 150-point equatorial profile (the dateline, where
% the regridded ERSST has no data) with their nearest neighbours.
    x(61) = x(60);
    x(62) = x(63);
end
