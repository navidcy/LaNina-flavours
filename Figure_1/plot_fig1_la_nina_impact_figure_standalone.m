%% Impact Figure One: La Nina precipitation deciles + SST anomaly composite
% Standalone version — no dependency on any private/in-house toolbox.
%
% Reproduces a 3-panel (2020/21, 2021/22, 2022/23) figure showing:
%   - Top:    Precipitation deciles (GPCC gridded monthly precipitation),
%             using the standard Bureau of Meteorology 7-class rainfall
%             decile scheme (Gibbs & Maher, 1967).
%   - Bottom: SST anomaly composite (HadISST), negative-SSTA shading only.
%
% -------------------------------------------------------------------------
% DEPENDENCIES
%   Required (MATLAB + toolboxes):
%     - MATLAB base + Mapping Toolbox (worldmap, pcolorm, load coastlines)
%   Required (small, standard, publicly available third-party packages —
%   NOT private code, safe to list as dependencies in a README):
%     - panel.m      https://github.com/mvberg/panel
%     - brewermap.m  https://github.com/DrosteEffect/BrewerMap
%     - rgb.m        e.g. https://github.com/emrekavur/rgb (named-color lookup)
%   Removed dependencies (this version no longer needs them):
%     - get_climdata.m, and the private class methods Categorize,
%       plotQuantitivemap, plotmap, TimeResolution, CalculateDeciles,
%       Region, Anomalies, PatternCorrelation. All of that logic is
%       reimplemented below using only ncread/prctile/pcolorm etc.
%     - Natural Earth shapefiles are also no longer needed: coastlines
%       now come from MATLAB's built-in `coastlines.mat`.
%
% REQUIRED DATA (download separately, point CONFIG at your local copies):
%   - GPCC monthly precipitation, 10' combined product (NetCDF)
%       https://opendata.dwd.de/climate_environment/GPCC/
%   - HadISST monthly SST (NetCDF)
%       https://www.metoffice.gov.uk/hadobs/hadisst/
% -------------------------------------------------------------------------

clear; clc; close all

%% ------------------------- USER CONFIGURATION --------------------------
CONFIG.precip_nc    = './data/gpcc_10_combined.nc';
CONFIG.sst_nc       = './data/HadISST_sst.nc';
CONFIG.output_dir   = './paperfigs_main/';
CONFIG.output_file  = [CONFIG.output_dir 'Impact_Figure_One_La_Nina_vertical.pdf'];

CONFIG.record_start_year = 1920;
CONFIG.record_end_year   = 2024;              % last full DJF season ending in this record
CONFIG.baseline_years    = 1990:2020;          % SST anomaly climatology baseline
CONFIG.event_years       = [2020 2021 2022];   % DJF season = Dec(year)-Jan-Feb(year+1)
CONFIG.season_labels     = {'2020/21','2021/22','2022/23'};

CONFIG.map_lat_limit = [-55 55];
CONFIG.map_lon_limit = [60 -35];               % Indo-Pacific view, crossing the dateline

if ~exist(CONFIG.output_dir, 'dir'); mkdir(CONFIG.output_dir); end

n_events = numel(CONFIG.event_years);   % one row of panels per La Nina season

% Seasons available for both fields: a DJF season labelled `year` needs
% Jan/Feb of year+1, so the last one starts in record_end_year-1.
years = CONFIG.record_start_year:(CONFIG.record_end_year-1);

%% ============================ LOAD DATA =================================
[precip, plat, plon, ptime] = load_netcdf_field(CONFIG.precip_nc);
[sst,    slat, slon, stime] = load_netcdf_field(CONFIG.sst_nc);

%% ================== PRECIPITATION: DJF SEASONAL DECILES =================
% Historical DJF seasonal-mean precipitation for every year in the record
% (needed both as the current-season field and as the reference
% distribution for the decile calculation).
DJF_precip = compute_djf_seasonal_series(precip, ptime, years);  % [nyear x nlat x nlon]

Ax_gridded_precip = cell(1, n_events);
decile_category   = cell(1, n_events);   % keep for pattern-correlation step

for i = 1:n_events
    yr_idx = find(years == CONFIG.event_years(i));
    current_field = squeeze(DJF_precip(yr_idx, :, :));
    decile_category{i} = bom_rainfall_decile_category(current_field, DJF_precip);

    Ax_gridded_precip{i} = plot_decile_map(decile_category{i}, plat, plon, ...
        CONFIG.map_lat_limit, CONFIG.map_lon_limit);
end

% Pattern correlations (whole domain, then east/west split) — diagnostic
% sanity checks, not required for the figure itself.
lon_west = CONFIG.map_lon_limit(1);
lon_east = CONFIG.map_lon_limit(2);
report_region_correlations(decile_category, plat, plon, [lon_west, lon_east], CONFIG.map_lat_limit, 'full domain', CONFIG.season_labels);
report_region_correlations(decile_category, plat, plon, [180, lon_east],      CONFIG.map_lat_limit, 'eastern half', CONFIG.season_labels);
report_region_correlations(decile_category, plat, plon, [lon_west, 180],      CONFIG.map_lat_limit, 'western half', CONFIG.season_labels);

%% ========================= SST ANOMALY COMPOSITE =========================
DJF_sst = compute_djf_seasonal_series(sst, stime, years);

baseline_idx = ismember(years, CONFIG.baseline_years);
sst_climatology = squeeze(mean(DJF_sst(baseline_idx, :, :), 1, 'omitnan'));

% Linear detrend at each grid cell across the full DJF series before
% taking anomalies (mirrors ano.lindetrend=1 in the original script).
DJF_sst_detrended = detrend_grid(DJF_sst, years);

% Blue half of an 11-colour red-blue diverging map (only negative SSTA are shown)
cm = flipud(brewermap(11, 'RdBu'));
blues = cm(1:6,:);

AxSST = cell(1, n_events);
for i = 1:n_events
    yr_idx = find(years == CONFIG.event_years(i));
    anomaly = squeeze(DJF_sst_detrended(yr_idx, :, :)) - sst_climatology;
    AxSST{i} = plot_negative_ssta_map(anomaly, slat, slon, blues, ...
        CONFIG.map_lat_limit, CONFIG.map_lon_limit);
end

%% ============================ ASSEMBLE FIGURE =============================
Fig = figure('visible','on');
set(Fig,'Color','White');
set(Fig,'Position',[100 100 842 888]);

% Three columns: season labels | maps (one row per season) | colour bar
p = panel();
p.pack('h', {0.05 0.7 0.2});
p(1).pack(n_events, 1);
p(2).pack(n_events, 1);
p(3).pack(1);

% Left column: season labels
for i = 1:n_events
    p(1,i,1).select();
    text(0.3, 0.5, CONFIG.season_labels{i}, 'FontSize', 20, 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'Center', 'VerticalAlignment', 'Middle');
    set(gca, 'visible', 'off');
end

% Middle column: SST and precipitation-decile maps overlaid in one panel per
% season; individual colour bars are switched off...
for i = 1:n_events
    p(2,i,1).select([AxSST{i}, Ax_gridded_precip{i}]);
    colorbar(AxSST{i}, 'off');
    if i < n_events
        colorbar(Ax_gridded_precip{i}, 'off');
    end
end

% ...and a single decile colour bar goes in the right column.
p(3,1).select(colorbar(Ax_gridded_precip{n_events}));
p.de.margin = 1;
p.marginbottom = 25;

decile_labels = {'Lowest on record','Very Much Below Average','Below Average', ...
                  'Average','Above Average','Very Much Above Average','Highest on Record'};
ch = findall(Fig, 'tag', 'Colorbar');
ch(1).TickLabels = decile_labels;
ch(1).Ticks = linspace(0.5, 6.5, 7);
ch(1).Position = [0.77 0.2 0.05 0.6];
ch(1).FontSize = 15;
ch(1).Label.String = 'Precipitation deciles';
ch(1).Label.Rotation = 0;
ch(1).Label.Position = [1.9 7.5 0];
ch(1).Label.FontWeight = 'b';
ch(1).Label.FontSize = 17;
ch(2).FontSize = 17;
ch(2).Label.FontWeight = 'b';

exportgraphics(Fig, CONFIG.output_file, 'ContentType', 'image');
fprintf('Figure saved to: %s\n', CONFIG.output_file);

%% ============================================================================
%                                LOCAL FUNCTIONS
%% ============================================================================

function [data, lat, lon, time_datenum] = load_netcdf_field(nc_path)
% Reads a gridded NetCDF file, auto-detecting the main data variable
% (the one that isn't lat/lon/time), and converts the time coordinate to
% MATLAB datenum using the CF "units" attribute (e.g. "days since 1900-1-1").
    info = ncinfo(nc_path);
    varnames = {info.Variables.Name};
    coord_names = {'lat','latitude','lon','longitude','time','Time'};
    data_var = varnames(~ismember(varnames, coord_names));
    data_var = data_var{1};   % assume first non-coordinate variable is the field

    data = ncread(nc_path, data_var);
    lat  = ncread(nc_path, pick_name(varnames, {'lat','latitude'}));
    lon  = ncread(nc_path, pick_name(varnames, {'lon','longitude'}));
    time_raw = ncread(nc_path, pick_name(varnames, {'time','Time'}));

    time_units = ncreadatt(nc_path, pick_name(varnames, {'time','Time'}), 'units');
    tok = regexp(time_units, '(days|hours) since (\d+-\d+-\d+)', 'tokens', 'once');
    base_date = datenum(tok{2}, 'yyyy-mm-dd');
    if strcmpi(tok{1}, 'hours')
        time_datenum = base_date + double(time_raw) / 24;
    else
        time_datenum = base_date + double(time_raw);
    end
end

function name = pick_name(varnames, candidates)
    idx = find(ismember(varnames, candidates), 1);
    if isempty(idx)
        error('None of the expected variable names (%s) found in file.', strjoin(candidates, ', '));
    end
    name = varnames{idx};
end

function djf_series = compute_djf_seasonal_series(data, time_datenum, years)
% Averages monthly data over Dec(year)-Jan(year+1)-Feb(year+1) for each
% year in `years`. Assumes data is [nlon x nlat x ntime] as read by ncread
% (time last); output is [nyear x nlat x nlon] with lat/lon reordered to
% [lat x lon] for consistency with plotting functions.
    dv = datevec(time_datenum);
    sz = size(data);
    nlat = sz(2); nlon = sz(1);   % ncread convention: dim1=lon, dim2=lat
    djf_series = NaN(numel(years), nlat, nlon);

    for k = 1:numel(years)
        yr = years(k);
        want = (dv(:,1)==yr   & dv(:,2)==12) | ...
               (dv(:,1)==yr+1 & dv(:,2)==1)  | ...
               (dv(:,1)==yr+1 & dv(:,2)==2);
        if sum(want) < 3
            continue   % incomplete season (e.g. record edge) -> leave as NaN
        end
        seasonal_slice = mean(data(:,:,want), 3, 'omitnan');   % [nlon x nlat]
        djf_series(k,:,:) = permute(seasonal_slice, [2 1]);     % -> [lat x lon]
    end
end

function category = bom_rainfall_decile_category(current_field, historical_series)
% Standard Bureau of Meteorology 7-class rainfall decile scheme
% (Gibbs & Maher, 1967), computed per grid cell:
%   0 = lowest on record        1 = very much below average (decile 1)
%   2 = below average (deciles 2-3)     3 = average (deciles 4-7)
%   4 = above average (deciles 8-9)     5 = very much above average (decile 10)
%   6 = highest on record
% historical_series is [nyear x nlat x nlon]; current_field is [nlat x nlon].
    [nlat, nlon] = size(current_field);
    category = NaN(nlat, nlon);
    for ii = 1:nlat
        for jj = 1:nlon
            hist_vals = squeeze(historical_series(:, ii, jj));
            hist_vals = hist_vals(~isnan(hist_vals));
            val = current_field(ii, jj);
            if isempty(hist_vals) || isnan(val)
                continue
            end
            lo = min(hist_vals); hi = max(hist_vals);
            p10 = prctile(hist_vals, 10);
            p30 = prctile(hist_vals, 30);
            p70 = prctile(hist_vals, 70);
            p90 = prctile(hist_vals, 90);

            if val <= lo
                category(ii,jj) = 0;
            elseif val >= hi
                category(ii,jj) = 6;
            elseif val < p10
                category(ii,jj) = 1;
            elseif val < p30
                category(ii,jj) = 2;
            elseif val <= p70
                category(ii,jj) = 3;
            elseif val <= p90
                category(ii,jj) = 4;
            else
                category(ii,jj) = 5;
            end
        end
    end
end

function detrended = detrend_grid(series, years)
% Removes a linear trend (fit against `years`) at every grid cell.
% series is [nyear x nlat x nlon].
    [ny, nlat, nlon] = size(series);
    detrended = NaN(size(series));
    x = years(:);
    for ii = 1:nlat
        for jj = 1:nlon
            y = squeeze(series(:, ii, jj));
            valid = ~isnan(y);
            if sum(valid) < 3
                continue
            end
            p = polyfit(x(valid), y(valid), 1);
            trend = polyval(p, x);
            detrended(:, ii, jj) = y - trend + mean(y(valid));  % detrend, keep the mean level
        end
    end
end

function ax = plot_decile_map(category, lat, lon, lat_limit, lon_limit)
% 7-class discrete decile map, built entirely with base Mapping Toolbox
% functions (no external shapefiles required).

    % One colour per category 0..6: browns (dry) -> white (average) -> greens (wet).
    colors = [80 57 20; 122 90 39; 170 150 97; 255 255 255; ...
              157 188 182; 67 104 96; 38 68 57] / 255;

    ax = axes;
    worldmap(lat_limit, lon_limit);
    pcolorm(lat, lon, category');
    colormap(ax, colors);
    caxis(ax, [0 7]);
    add_coastlines_without_labels(ax);
end

function ax = plot_negative_ssta_map(anomaly, lat, lon, colors, lat_limit, lon_limit)
% Negative-SSTA-only composite map (values > 0 masked out / left blank).
    plot_field = anomaly;
    plot_field(plot_field > 0) = NaN;

    ax = axes;
    worldmap(lat_limit, lon_limit);
    pcolorm(lat, lon, plot_field');
    colormap(ax, colors);
    caxis(ax, [-1.5 0]);
    add_coastlines_without_labels(ax);
    cb = colorbar(ax);
    cb.Label.String = 'Negative SSTA';
end

function add_coastlines_without_labels(ax)
% Grey coastlines from MATLAB's built-in coastlines.mat; no meridian/parallel labels.
    load coastlines coastlat coastlon
    plotm(coastlat, coastlon, 'Color', [0.4 0.4 0.4]);
    setm(ax, 'MLabelLocation', [], 'PLabelLocation', []);
end

function r = area_weighted_pattern_correlation(field1, field2, lat)
% Pattern (spatial) correlation between two same-sized [lat x lon] fields,
% weighted by cos(latitude) to account for shrinking grid-cell area toward
% the poles. NaNs (land/missing) are excluded from both fields.
    w = repmat(cosd(lat(:)), 1, size(field1,2));
    valid = ~isnan(field1) & ~isnan(field2);
    x = field1(valid); y = field2(valid); wv = w(valid);

    xm = sum(wv.*x)/sum(wv);
    ym = sum(wv.*y)/sum(wv);
    cov_xy = sum(wv.*(x-xm).*(y-ym));
    var_x  = sum(wv.*(x-xm).^2);
    var_y  = sum(wv.*(y-ym).^2);
    r = cov_xy / sqrt(var_x * var_y);
end

function report_region_correlations(category, lat, lon, lon_limit, lat_limit, region_name, season_labels)
% Prints pairwise pattern correlations between the three seasons,
% restricted to a lon/lat sub-region. season_labels names the seasons in
% the printout.

    lat_mask = lat >= lat_limit(1) & lat <= lat_limit(2);
    if lon_limit(1) < lon_limit(2)
        lon_mask = lon >= lon_limit(1) & lon <= lon_limit(2);
    else
        lon_mask = lon >= lon_limit(1) | lon <= lon_limit(2);  % wraps the date line
    end

    r12 = area_weighted_pattern_correlation(category{1}(lat_mask,lon_mask), category{2}(lat_mask,lon_mask), lat(lat_mask));
    r13 = area_weighted_pattern_correlation(category{1}(lat_mask,lon_mask), category{3}(lat_mask,lon_mask), lat(lat_mask));
    r32 = area_weighted_pattern_correlation(category{3}(lat_mask,lon_mask), category{2}(lat_mask,lon_mask), lat(lat_mask));

    fprintf('--- Pattern correlations (%s) ---\n', region_name);
    fprintf('  %s vs %s: %.3f\n', season_labels{1}, season_labels{2}, r12);
    fprintf('  %s vs %s: %.3f\n', season_labels{1}, season_labels{3}, r13);
    fprintf('  %s vs %s: %.3f\n', season_labels{3}, season_labels{2}, r32);
end
