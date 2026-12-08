%% Figure 3: SST + OLR composites for CP vs EP La Nina events, all seasons
% Standalone version — no dependency on any private/in-house toolbox.
%
% Reproduces an 8-panel figure: rows = seasons (JJA, SON, DJF, MAM+),
% columns = event type (CP La Nina, EP La Nina). Each panel shows an SST
% anomaly composite (filled, with Monte-Carlo significance markers)
% overlaid with OLR anomaly composite contours.
%
% -------------------------------------------------------------------------
% DEPENDENCIES
%   Required (MATLAB + toolboxes):
%     - MATLAB base + Mapping Toolbox (worldmap, pcolorm, contourm)
%   Required (standard, public third-party packages):
%     - panel.m      https://github.com/mvberg/panel
%     - brewermap.m  https://github.com/DrosteEffect/BrewerMap   (replaces
%       the private MyColormap_SSTA.mat colormap file)
%   Removed dependencies (this version no longer needs them):
%     - get_climdata.m and the private class methods Region, Period,
%       Anomalies, TimeResolution, Composite, plotmap, plotmapcontour.
%       All reimplemented below with ncread/prctile/pcolorm/contourm etc.
%
%   NOT reproducible from code alone — you must supply this yourself:
%     - EventYears_for_Composites(50001/50002, ...) pulled CP/EP La Nina
%       event years from your own ENSO classification. That classification
%       is data, not an algorithm this script can regenerate. Fill in
%       CONFIG.CP_event_years and CONFIG.EP_event_years below with the
%       actual year lists from your classification (e.g. export them once
%       from your existing pipeline and hard-code or load them from a
%       plain .csv/.mat that you also publish alongside this script).
%
% REQUIRED DATA (download separately, point CONFIG at your local copies):
%   - HadISST monthly SST (NetCDF)   https://www.metoffice.gov.uk/hadobs/hadisst/
%   - NOAA-CIRES 20th Century Reanalysis monthly OLR (ulwrf.ntat.mon.mean.nc)
%       https://psl.noaa.gov/data/gridded/data.20thC_ReanV3.html
% -------------------------------------------------------------------------

clear; clc; close all

%% ------------------------- USER CONFIGURATION --------------------------
CONFIG.sst_nc = '~/Dropbox/UNIMelb/Climate_data/Clim_data/HadISST2024/HadISST_sst.nc';
CONFIG.olr_nc = '/Volumes/MBFextSSD/NOAA_20C_reanalysis/OLR/ulwrf.ntat.mon.mean.nc';
CONFIG.output_file = './paperfigs_main/Fig1_Gridded_SST_OLR_Composite__EP_CP_La_Nina_All_Seasons_.pdf';

CONFIG.year_start = 1900;
CONFIG.year_end   = 2016;

% Broad load/crop region (lonmin lonmax latmax latmin, matching original convention)
CONFIG.data_region_lon = [75 -30];
CONFIG.data_region_lat = [55 -55];

% Final plotting extent
CONFIG.plot_lon = [85 -32];
CONFIG.plot_lat = [-54 50];

% Seasons: {name, start_month, window_len} -> window covers
% (window_len + 1) months starting at start_month.
CONFIG.seasons = { ...
    'JJA', 6, 2; ...
    'SON', 9, 2; ...
    'DJF', 12, 2; ...
    'MAM+', 3, 2 };

% *** REQUIRED: fill these in from your own ENSO/La Nina classification ***
% Season-year convention: a season is labelled by the calendar year of its
% *start* month (matches compute_seasonal_series below), i.e. a DJF season
% labelled 2020 = Dec 2020 + Jan 2021 + Feb 2021.
CONFIG.CP_event_years = [];   % e.g. [1999 2005 2008 2011 2016 2020 2021 ...]
CONFIG.EP_event_years = [];   % e.g. [1988 1998 2007 2010 2020 ...]
CONFIG.event_labels   = {'CP events','EP events'};

CONFIG.lindetrend = false;
CONFIG.nboot      = 1000;
CONFIG.siglevel   = 0.1;

if isempty(CONFIG.CP_event_years) || isempty(CONFIG.EP_event_years)
    error(['CONFIG.CP_event_years / CONFIG.EP_event_years are empty. ' ...
           'These must come from your own ENSO/La Nina event classification ' ...
           '(previously EventYears_for_Composites(50001/50002,...)) - ' ...
           'this script cannot regenerate that classification from the ' ...
           'raw SST/OLR data alone. Fill them in above before running.']);
end

%% ============================ LOAD & PREP DATA ============================
[sst, slat, slon, stime] = load_netcdf_field(CONFIG.sst_nc);
[olr, olat, olon, otime] = load_netcdf_field(CONFIG.olr_nc);

[sst, slat, slon] = crop_to_region(sst, slat, slon, CONFIG.data_region_lon, CONFIG.data_region_lat);
[olr, olat, olon] = crop_to_region(olr, olat, olon, CONFIG.data_region_lon, CONFIG.data_region_lat);

[sst, stime] = crop_to_years(sst, stime, CONFIG.year_start, CONFIG.year_end);
[olr, otime] = crop_to_years(olr, otime, CONFIG.year_start, CONFIG.year_end);

sst_anom_monthly = compute_monthly_anomalies(sst, stime, CONFIG.lindetrend);
olr_anom_monthly = compute_monthly_anomalies(olr, otime, CONFIG.lindetrend);

cm = flipud(brewermap(21, 'RdBu'));   % replaces private MyColormap_SSTA.mat

%% ======================== COMPOSITES, ALL SEASONS =========================
% For every season (row) and event type (column) draw two overlaid map axes:
% the SST composite (shading + significance dots) and the OLR composite
% (contours). They are placed into the panel layout further down.
nSeasons = size(CONFIG.seasons, 1);
event_year_lists = {CONFIG.CP_event_years, CONFIG.EP_event_years};
nTypes = numel(event_year_lists);   % CP, EP

Ax_var     = cell(nTypes, nSeasons);   % SST axes
Ax_var_OLR = cell(nTypes, nSeasons);   % OLR axes

for s = 1:nSeasons
    season_name  = CONFIG.seasons{s,1};
    start_month  = CONFIG.seasons{s,2};
    window_len   = CONFIG.seasons{s,3};

    [sst_seas, season_years] = compute_seasonal_series(sst_anom_monthly, stime, start_month, window_len);
    [olr_seas, ~]            = compute_seasonal_series(olr_anom_monthly, otime, start_month, window_len);

    for e = 1:nTypes
        event_years = event_year_lists{e};

        [sst_composite, sst_sig] = composite_with_significance( ...
            sst_seas, season_years, event_years, CONFIG.nboot, CONFIG.siglevel);
        [olr_composite, ~] = composite_with_significance( ...   % OLR significance not shown
            olr_seas, season_years, event_years, CONFIG.nboot, CONFIG.siglevel);

        Ax_var{e,s} = plot_sst_composite_map(sst_composite, sst_sig, slat, slon, cm, ...
            CONFIG.plot_lat, CONFIG.plot_lon, [-2 2]);
        title(sprintf('%s - %s', CONFIG.event_labels{e}, season_name));

        Ax_var_OLR{e,s} = plot_olr_contour_map(olr_composite, olat, olon, ...
            CONFIG.plot_lat, CONFIG.plot_lon, -15:5:15);
    end
end

%% ============================ ASSEMBLE FIGURE =============================
Fig = figure('visible','on');
set(Fig,'Color','White');
set(Fig,'Position',[734 9 982 968]);

% Layout:
%   p(1)     : thin top strip with the column titles (CP / EP)
%   p(2,1)   : season labels, one per row (4 rows)
%   p(2,2)   : the nSeasons x nTypes grid of maps
%   p(2,3,2) : the shared SST colour bar
p = panel();
p.pack('v', {0.005 0.995});
p(1).pack('h', {0.05 0.45 0.45 0.01});
p(2).pack('h', {0.05 0.9 0.01});
p(2,1).pack('v', {0.25 0.25 0.25 0.25});
p(2,2).pack(nSeasons, nTypes);
p(2,3).pack('v', {0.1 0.8 0.1});

% Column titles
for e = 1:nTypes
    p(1, e+1).select();
    text(0.5, 0.5, CONFIG.event_labels{e}, 'FontSize', 20, 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'Center', 'VerticalAlignment', 'Middle');
    set(gca, 'visible', 'off');
end

% Row (season) labels
for s = 1:nSeasons
    p(2,1,s).select();
    text(0.5, 0.5, CONFIG.seasons{s,1}, 'FontSize', 20, 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'Center', 'VerticalAlignment', 'Top');
    set(gca, 'visible', 'off');
end

% Move each SST + OLR axes pair into its grid cell, dropping the per-panel
% titles and colour bars (one shared colour bar is added below).
for s = 1:nSeasons
    for e = 1:nTypes
        p(2,2,s,e).select([Ax_var{e,s}, Ax_var_OLR{e,s}]);
        Ax_var{e,s}.Title.String = [];
        ch = findall(Fig, 'tag', 'Colorbar'); delete(ch);
    end
end

p.margin = 0; p.fontsize = 18;
p.marginright = 12; p.marginleft = 4;
p.marginbottom = 14; p.margintop = 2;
p.de.margin = 7;
p(2,3).marginleft = 21;

% Shared SST colour bar, taken from the last panel
p(2,3,2).select(colorbar(Ax_var{nTypes, nSeasons}, 'location', 'East'));
ch = findall(Fig, 'tag', 'Colorbar');
ylabel(ch, 'SSTA (^{\circ}C)');

exportgraphics(Fig, CONFIG.output_file, 'ContentType', 'image');
fprintf('Figure saved to: %s\n', CONFIG.output_file);

%% ============================================================================
%                                LOCAL FUNCTIONS
%% ============================================================================

function [data, lat, lon, time_datenum] = load_netcdf_field(nc_path)
% Reads a gridded NetCDF file, auto-detecting the main data variable, and
% converts time to MATLAB datenum via the CF "units" attribute.
    info = ncinfo(nc_path);
    varnames = {info.Variables.Name};
    coord_names = {'lat','latitude','lon','longitude','time','Time'};
    data_var = varnames(~ismember(varnames, coord_names));
    data_var = data_var{1};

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

function [data, lat, lon] = crop_to_region(data, lat, lon, lonlim, latlim)
% lonlim/latlim given as [max min] or [min max]; handles longitude wrap.
% Converts longitudes to -180..180 convention if the file uses 0..360.
    if any(lon > 180)
        lon = mod(lon + 180, 360) - 180;
        [lon, sort_idx] = sort(lon);
        data = data(sort_idx, :, :);
    end
    lat_lo = min(latlim); lat_hi = max(latlim);
    lat_mask = lat >= lat_lo & lat <= lat_hi;

    lon_a = lonlim(1); lon_b = lonlim(2);
    if lon_a <= lon_b
        lon_mask = lon >= lon_a & lon <= lon_b;
    else
        lon_mask = lon >= lon_a | lon <= lon_b;   % wraps the date line
    end

    data = data(lon_mask, lat_mask, :);
    lat  = lat(lat_mask);
    lon  = lon(lon_mask);
end

function [data, time_datenum] = crop_to_years(data, time_datenum, year_start, year_end)
% Keeps the time steps whose calendar year is within [year_start, year_end].
    dv = datevec(time_datenum);
    mask = dv(:,1) >= year_start & dv(:,1) <= year_end;
    data = data(:, :, mask);
    time_datenum = time_datenum(mask);
end

function anomaly = compute_monthly_anomalies(data, time_datenum, lindetrend)
% Subtracts the per-calendar-month climatology (mean over the whole
% loaded record) from every month. Optionally removes a linear trend
% (fit against time in years) at each grid cell first.
    dv = datevec(time_datenum);
    sz = size(data);
    anomaly = NaN(sz);

    working = data;
    if lindetrend
        t_years = dv(:,1) + (dv(:,2)-1)/12;
        for ii = 1:sz(1)
            for jj = 1:sz(2)
                y = squeeze(data(ii,jj,:));
                valid = ~isnan(y);
                if sum(valid) < 3, continue; end
                pfit = polyfit(t_years(valid), y(valid), 1);
                working(ii,jj,:) = y - polyval(pfit, t_years) + mean(y(valid));
            end
        end
    end

    for m = 1:12
        idx = dv(:,2) == m;
        clim = mean(working(:,:,idx), 3, 'omitnan');
        anomaly(:,:,idx) = working(:,:,idx) - clim;
    end
end

function [seasonal_series, season_years] = compute_seasonal_series(data, time_datenum, start_month, window_len)
% Averages `window_len + 1` consecutive months starting at `start_month`,
% for every year present in the record. A season is labelled by the
% calendar year of its *start* month (e.g. DJF labelled 2020 = Dec 2020 +
% Jan/Feb 2021), matching the EventYears_for_Composites convention.
    dv = datevec(time_datenum);
    all_years = unique(dv(:,1));
    season_years = all_years(:)';
    sz = size(data);
    seasonal_series = NaN(numel(season_years), sz(1), sz(2));

    months_in_season = mod(start_month - 1 + (0:window_len), 12) + 1;

    for k = 1:numel(season_years)
        yr = season_years(k);
        want = false(size(dv,1),1);
        for mi = 1:numel(months_in_season)
            mon = months_in_season(mi);
            yr_offset = floor((start_month - 1 + (mi-1)) / 12);
            want = want | (dv(:,1) == yr + yr_offset & dv(:,2) == mon);
        end
        if sum(want) < numel(months_in_season)
            continue   % incomplete season at record edge
        end
        seasonal_series(k,:,:) = mean(data(:,:,want), 3, 'omitnan');
    end
end

function [composite, sig_mask] = composite_with_significance(seasonal_series, season_years, event_years, nboot, siglevel)
% Composite mean over `event_years`, tested against a Monte Carlo null
% distribution built from random same-size samples of all available
% seasons (two-tailed test at each grid cell).
    % Event seasons, keeping only those with no missing values anywhere
    event_idx = find(ismember(season_years, event_years));
    valid_event_idx = event_idx(all(all(~isnan(seasonal_series(event_idx,:,:)),2),3));

    composite = squeeze(mean(seasonal_series(valid_event_idx,:,:), 1, 'omitnan'));

    % Null distribution: composites of n_event seasons drawn at random (with
    % replacement) from all complete seasons
    all_idx = find(~isnan(squeeze(seasonal_series(:,1,1))));
    n_event = numel(valid_event_idx);
    [~, nlat, nlon] = size(seasonal_series);

    boot_means = NaN(nboot, nlat, nlon);
    for b = 1:nboot
        samp = all_idx(randi(numel(all_idx), n_event, 1));
        boot_means(b,:,:) = mean(seasonal_series(samp,:,:), 1, 'omitnan');
    end

    % Two-tailed p-value: fraction of random composites at least as large in magnitude
    pval = NaN(nlat, nlon);
    for ii = 1:nlat
        for jj = 1:nlon
            pval(ii,jj) = mean(abs(boot_means(:,ii,jj)) >= abs(composite(ii,jj)));
        end
    end
    sig_mask = pval < siglevel;
end

function ax = plot_sst_composite_map(field, sig_mask, lat, lon, colors, lat_limit, lon_limit, caxis_lim)
% Shaded SST composite on a new map axes, with coastlines, yellow dots where
% sig_mask is true, and a colour bar.
    ax = axes;
    worldmap(lat_limit, lon_limit);
    pcolorm(lat, lon, field');
    colormap(ax, colors);
    caxis(ax, caxis_lim);
    load coastlines coastlat coastlon
    plotm(coastlat, coastlon, 'Color', [0.3 0.3 0.3]);

    % Significance markers: subsample the grid so markers aren't overplotted.
    step = max(1, round(numel(lat)/25));
    [LON, LAT] = meshgrid(lon(1:step:end), lat(1:step:end));
    sig_sub = sig_mask(1:step:end, 1:step:end)';
    plotm(LAT(sig_sub), LON(sig_sub), '.', 'Color', 'y', 'MarkerSize', 4);
    colorbar(ax);
end

function ax = plot_olr_contour_map(field, lat, lon, lat_limit, lon_limit, levels)
% OLR composite contours on a new, transparent map axes (to overlay the SST map).
    ax = axes;
    worldmap(lat_limit, lon_limit);
    axis(ax, 'off');
    set(ax, 'Color', 'none');
    contourm(lat, lon, field', levels, 'LineColor', 'k', 'LineWidth', 1);
end
