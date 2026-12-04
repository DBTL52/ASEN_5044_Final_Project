function cellArray = threeD2Cell(threeDArray)
%threeD2Cell is a function that takes a 3D array and gets rid of the nans
%   and places them into a cell array of each individual measurement. It is
%   assumed that the Array follows the following (station,k step,type)
%-----------------------inputs---------------------------------------------
%   threeDArray - the 3D Array wanted to be split [ex. size = (3,12,1401)]
%-----------------------outputs--------------------------------------------
%   cellArray - the cell array that hold the split up array elements
%   without nans [ex, {1401}(3*n) where n is the amount of stations that
%   are visible.
%-----------------------Notes----------------------------------------------
%   To call the measurement at time k then say yk = cellArray{k}

% Make the cell array
cellArray = cell(size(threeDArray,2),1);
for idx = 1:size(threeDArray,2)
    % This k time measurement
    tempMatrix = squeeze(threeDArray(:,idx,:))';

    % Vecotirize
    tempMatrix = tempMatrix(:); 

    % Remove all nans and save
    cellArray{idx} = tempMatrix(~isnan(tempMatrix));
end