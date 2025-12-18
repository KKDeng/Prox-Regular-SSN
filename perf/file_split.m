function [name1] = file_split(basename)


if contains(basename,'Leukemia')
    name1 = 'Leukemia';
elseif contains(basename,'Arabidopsis')
    name1 = 'Arabidopsis';
elseif contains(basename,'ER')
    name1 = 'ER';
elseif contains(basename,'Ross.small')
    name1 = 'Ross.small';
elseif contains(basename,'Ross.large')
    name1 = 'Ross.large';
elseif contains(basename,'Staunton100')
    name1 = 'Staunton100';
elseif contains(basename,'Lymph')
    name1 = 'Lymph';
elseif contains(basename,'Staunton200')
    name1 = 'Staunton200';
elseif contains(basename,'Staunton500')
    name1 = 'Staunton500';
elseif contains(basename,'hereditarybc')
    name1 = 'hereditarybc';
elseif contains(basename,'EQTL.large')
    name1 = 'eqtl.large';
elseif contains(basename,'EQTL.small')
    name1 = 'eqtl.small';
elseif contains(basename,'Breast')
    name1 = 'Breast';
    elseif contains(basename,'nutrimouse')
    name1 = 'nutrimouse';
else
    name1 = '';
end

% 
% if ~isempty(name1)
%     name1 = [name1 ' & '];
% end














