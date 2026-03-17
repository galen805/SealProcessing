% reads in seal data for specified cruises
% created 2026 galen wilcox

%% read in and clean data
% variables of interest
variableNames = {'TEMP_ADJUSTED','PRES_ADJUSTED','LATITUDE','LONGITUDE','PSAL_ADJUSTED','JULD'};

divedata={};
for i=1:length(cruise_id)
    % see available seals for this cruise
    files = dir(sprintf(['%s/jupyter-froqu/MEOP_process' ...
        '/public/MEOP-CTD_2021-11-26/%s/DATA/%s*list.csv'],sealpath_root,country{i},cruise_id{i}));
    file_names = {files.name};
    stripped_names = erase(file_names, '_list.csv');

    % loop through all dives
    for sealnum=1:length(stripped_names)
 
        seal_id=stripped_names{sealnum};
        divedata_temporary = {};

        [divedata_temporary,alldive_descriptions,~] = MEOP_reader3(sealpath_root,country(i),seal_id,variableNames);

        
        for j=1:length(divedata_temporary)
            month=alldive_descriptions{j,11};
            months_all(j)=month;
            lati=alldive_descriptions{j,5};
            longi=mod(alldive_descriptions{j,6},360);

            if size(divedata_temporary{j,1},1) < 1 % remove empties
                divedata_temporary{j,1}=[];
            elseif table2array(divedata_temporary{j,1}(end,2))<target_depth
                divedata_temporary{j,1}=[];
            elseif lati<lat_region(1) || lati>lat_region(2) || longi<lon_region(1) || longi>lon_region(2)
                divedata_temporary{j,1}=[];
            elseif ~ismember(month,desired_months)
                divedata_temporary{j,1}=[];
            end

        end
        nonEmpty = ~cellfun('isempty', divedata_temporary);
        divedata_temporary = divedata_temporary(nonEmpty);

        divedata=[divedata;divedata_temporary];
    end
end


%% prepare data for plotting
M=length(divedata);
temp=NaN(100,M);
pres=NaN(100,M);
sal=NaN(100,M);
juld=NaN(100,M);
latdat=zeros(M,1);
londat=zeros(M,1);

for j=1:M
    len=height(divedata{j,1}(:,1));
    temp(1:len,j)=table2array(divedata{j,1}(:,1));
    pres(1:len,j)=table2array(divedata{j,1}(:,2));
    sal(1:len,j)=table2array(divedata{j,1}(:,5));
    juld(1:len,j)=table2array(divedata{j,1}(:,6));

    % lat and lon are defined for each dive location, not variable in time
    latdat(j,1)=table2array(divedata{j,1}(1,3));
    londat(j,1)=mod(table2array(divedata{j,1}(1,4)),360);
end
temp = temp';
sal=sal';
pres=pres';


% convert to absolute salinity and potential temperature
[salA, ~] = gsw_SA_from_SP(sal,pres,londat,latdat);
Potemp = gsw_pt_from_t(salA,temp,pres); % referenced to surface pressure (zero)

% date range
minday=ceil(min(juld,[],'all','omitnan'));
maxday=ceil(max(juld,[],'all','omitnan'));
Dmin = datetime(1950,01,01, 'Format','u-MM-dd HH:mm:ss') + caldays(minday);
Dmax = datetime(1950,01,01, 'Format','u-MM-dd HH:mm:ss') + caldays(maxday);

% compute mean of water column
pbinsize=40;
pbins=[0:pbinsize:max(pres,[],'all')];

mean_range=[1:size(Potemp,1)];
pres2=pres(mean_range,:);
sal2=salA(mean_range,:);
temp2=Potemp(mean_range,:);
for k=2:length(pbins)
    Potemp_mean(k-1)=mean(temp2(pres2>=pbins(k-1) & pres2<=pbins(k)),'omitnan');
    salA_mean(k-1)=mean(sal2(pres2>=pbins(k-1) & pres2<=pbins(k)),'omitnan');
    p_binned(k-1)=(pbins(k)+pbins(k-1))/2;
end


% --- color code profiles by mean temperature using cmocean('thermal') ---
meanT = mean(Potemp, 2, 'omitnan');          % mean θ per profile
cmap0 = cmocean('thermal', 100);             % thermal colormap

% fixed color limits
clim = [-2 1.5];

% normalize meanT to [0,1] using fixed limits
normT = (meanT - clim(1)) ./ diff(clim);
normT = max(0, min(1, normT));               % clip to [0,1]

% assign RGB color for each profile
cmap = interp1(linspace(0,1,100), cmap0, normT);