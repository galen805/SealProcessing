% plots a timeseries of MEOP CTD data from a given seal tag
% created 2026 galen wilcox
clear;clc;close all

% output
%   smoothed potential temperature time x depth
%   smoothed potential density time x depth
%   smoothed absolute salinity time x depth

% requirements:
%   cmocean for colorbar construction
%
%   GSW toolbox for density calculations
%
%   path to the MEOP database downloaded from 
%   https://meop.net/database/meop-databases/meop-ctd-database.html

addpath(genpath('/Users/galenwilcox/Documents/MATLAB/cmocean'))
addpath(genpath('/Users/galenwilcox/Documents/MATLAB/GSW'))


% specify data location
sealpath_root = '/Users/galenwilcox/Documents/MATLAB/DATA/MEOP CTD';
% the full path should look like sealpath_root/jupyter-froqu/MEOP_process/public/...

%% specify region and seal tags
region = 'Ross';

lat_region=[-79,-72];
lon_region=[160,188]; % E (0) to W (360)
country=["AUSTRALIA";"AUSTRALIA";"AUSTRALIA"];
cruise_id=["ct85";"ct119";"ct150"];

%% read data
target_depth = 200; % minumum depth
desired_months=[1:12];

binsize_days = 10;
pbinsize = 50;
pbins_end = 800;

seal_profile_reader


%% calculations
% calculate density anomaly
CT = gsw_CT_from_pt(salA, Potemp);
dens = gsw_rho(salA, CT, 0.1) - 1000;

epoch = datetime(1950,1,1);
juld_datetime = epoch + days(juld(1,:));
juld_doy = mod(day(juld_datetime, 'dayofyear') - 1, 365) + 1;

% sort all profiles by day of year
[juld_doy, idx] = sort(juld_doy);
Potemp1 = Potemp(idx,:);
salA1   = salA(idx,:);
pres1   = pres(idx,:);
dens1   = dens(idx,:);


%% 10-day bin averaging in day-of-year space (climatology) with pressure binning
pbins = 0:pbinsize:pbins_end;
p_binned = (pbins(1:end-1) + pbins(2:end))/2;

% Day-of-year edges/centers (non-leap climatology: 1..365)
doy_edges   = (1:binsize_days:(365+binsize_days)).';   % e.g., 1,11,...,361,371
doy_centers = doy_edges(1:end-1) + binsize_days/2;     % e.g., 6,16,...,366
Bd = numel(doy_centers);
P  = numel(p_binned);

Potemp_10day_clim1 = NaN(Bd, P);
dens_10day_clim1   = NaN(Bd, P);
S_10day_clim1   = NaN(Bd, P);
Nprof_10day_clim1  = zeros(Bd, P);

min_prof = 1;

% Ensure DOY is 1..365
doy = juld_doy(:);

for b = 1:Bd
    d0 = doy_edges(b);
    d1 = doy_edges(b+1);

    % Wrap-around handling for the last bin (e.g., 361..371 wraps to 361..365 and 1..5)
    if d1 <= 366
        mask = (doy >= d0) & (doy < d1);
    else
        mask = (doy >= d0) | (doy < (d1 - 365));
    end

    if ~any(mask)
        continue
    end

    temp2 = Potemp1(mask,:);
    pres2 = pres1(mask,:);
    dens2 = dens1(mask,:);
    salA2 = salA1(mask,:);

    for k = 2:numel(pbins)
        inbin = (pres2 >= pbins(k-1)) & (pres2 < pbins(k));

        n_prof = sum(any(inbin, 2));

        if n_prof >= min_prof && any(inbin(:))
            Potemp_10day_clim1(b,k-1) = mean(temp2(inbin), 'omitnan');
            dens_10day_clim1(b,k-1)   = mean(dens2(inbin), 'omitnan');
            S_10day_clim1(b,k-1)   = mean(salA2(inbin), 'omitnan');
        end
    end
end


%% smooth all fields
sigma_t = 1;   % time smoothing (indices)
sigma_z = 1;   % vertical smoothing (indices)

S_10day_clim = gaussSmooth2_nansep(S_10day_clim1, sigma_t, sigma_z);
Potemp_10day_clim = gaussSmooth2_nansep(Potemp_10day_clim1, sigma_t, sigma_z);
dens_10day_clim = gaussSmooth2_nansep(dens_10day_clim1, sigma_t, sigma_z);


%% set up grid
dummy_year = 2001; % non-leap year for consistent month tick marks
x_dt = datetime(dummy_year,1,1) + days(doy_centers - 1);
x = datenum(x_dt);           % 1 x Bd
y = -1*p_binned(:);             % P x 1
[X,Y] = meshgrid(x, y);


%% Plot climatological seasonal cycle: DOY on x (rendered as dummy-year dates), depth on y
Z = Potemp_10day_clim';      % depth x DOYbin

figure('Color','w')
set(gcf,'pos',[200,600,600,400])

levels=[-2:0.1:-1];
contourf(X, Y, Z,levels,'EdgeColor','none');

grid on
xlabel('Month')
ylabel('Depth (m)')
title('Temperature')
set(gca,'fontsize',18)
axis tight

cb=discreteColorbar(gca,levels, cmocean('thermal'),'eastoutside','\circC',2);

% Month labels from dummy-year dates
ax = gca;
ax.XTickLabel = datestr(ax.XTick, 'mm');
exportgraphics(gcf,sprintf('plots/%s_temp.png',region),'resolution',300)


%% plot salinity
Z = S_10day_clim';

figure('Color','w')
set(gcf,'pos',[800,600,600,400])

levels=[33.8:0.1:35.2];
Z(Z<levels(1))=levels(1);
contourf(X, Y, Z,levels,'EdgeColor','none');

grid on
xlabel('Month')
ylabel('Depth (m)')
title('Salinity')
set(gca,'fontsize',18)
axis tight

cb=discreteColorbar(gca,levels, cmocean('haline'),'eastoutside','g/kg',2);

% Month labels from dummy-year dates
ax = gca;
ax.XTickLabel = datestr(ax.XTick, 'mm');
exportgraphics(gcf,sprintf('plots/%s_salinity.png',region),'resolution',300)

%% plot density
Z = dens_10day_clim';

figure('Color','w')
set(gcf,'pos',[200,100,600,400])

levels=[27.2:0.05:28.2];
Z(Z<levels(1))=levels(1);
contourf(X, Y, Z,levels,'EdgeColor','none');

grid on
xlabel('Month')
ylabel('Depth (m)')
title('Density')
set(gca,'fontsize',18)
axis tight

cb=discreteColorbar(gca,levels, cmocean('dense'),'eastoutside','kg/m^3',2);

% Month labels from dummy-year dates
ax = gca;
ax.XTickLabel = datestr(ax.XTick, 'mm');
exportgraphics(gcf,sprintf('plots/%s_density.png',region),'resolution',300)


%% save the climatology
save('TS_10day_climatology.mat','Potemp_10day_clim','S_10day_clim','dens_10day_clim','x','y','-v7');

