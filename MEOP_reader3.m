function [divedata,alldive_descriptions,data_info] = MEOP_reader3(sealpath_root,country,seal_id,variableNames)
    % reads multiple seal data profiles from the MEOP dataset
    % created 2026 galen wilcox

    %INPUTS
    % searches by country and seal_id, and extracts variableNames
    % NEW FORMAT variableNames ={depth-varying 2D variables, the 1D variables like lat, long, juld}

    %OUTPUTS
    %cell array of tabular data for each dive with column headers
    %description of all dives by that seal
    %

% extract data description if needed for reference
alldive_descriptions=readtable(sprintf(['%s/jupyter-froqu/MEOP_process' ...
        '/public/MEOP-CTD_2021-11-26/%s/DATA/%s_list.csv'],sealpath_root,country,seal_id));


% read NetCDF datafile for desired params

datafile=sprintf(['%s/jupyter-froqu/MEOP_process' ...
        '/public/MEOP-CTD_2021-11-26/%s/DATA/%s_all_prof.nc'],sealpath_root,country,seal_id);

data_info=ncinfo(datafile);


% Initialize an empty cell array to store the data
data = cell(1, numel(variableNames));

% read in data
for i = 1:numel(variableNames)
    
    % read that variable
    variableData = ncread(datafile, variableNames{i});
    [r,c]=size(variableData);

    if i==1
        divenum =1:1:c;
    end

    for j=1:numel(divenum)
        % for each dive number concatenate the data along the specified dimension

        % check dimension to determine how to tabulate
        if r > 1 & c > 1 % 2D variable, direct tabulate
            data{j,i} = variableData(:,divenum(j));

        else % 1D variable, project onto whole column
            data{j,i} = ones(length(data{j,1}),1)*variableData(divenum(j));
        end
    end
end

% format output
divedata=cell(numel(divenum),1); %outputs jx1 cell array containing data tables for different dives

for j=1:numel(divenum)
    divedata{j,1} = table(data{j,:}, 'VariableNames', variableNames);
    divedata{j,1} = rmmissing(divedata{j,1});
end


end