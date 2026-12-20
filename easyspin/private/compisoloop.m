% Provides a centralized loop over components and isotopologues that all
% simulation functions (pepper/garlic/chili/salt/saffron) need.
%
% Inputs:
%   simfcn                single-isotopologue simulation function
%                         (@pepper_single, @garlic_single, etc), called as
%                         [x,spec,info] = simfcn(Sys,Exp,Opt)
%   Sys                   spin system(s)
%   Exp                   experimental parameters
%   Opt                   simulation options
%   autoRange             whether the sweep range should be determined automatically
%   thirdOutput           whether the third output argument has been requested
%   separateComponents    whether to return components/isotopologues separately
%   includeInverseDomain  whether to accumulate info.fd and return the
%                         pulse EPR info fields (saffron), default false
%
% Outputs:
%   x      abscissa
%   spec   simulated spectrum or time trace
%   info   structure with additional information

function [x,spec,info] = compisoloop(simfcn,Sys,Exp,Opt,autoRange,thirdOutput,separateSpectra,includeInverseDomain)

if nargin<8, includeInverseDomain = false; end

info = struct;

if ~iscell(Sys), Sys = {Sys}; end

nComponents = numel(Sys);
logmsg(1,'  number of component spin systems: %d',nComponents);

% Determine isotopologues for each component
for c = 1:nComponents
  SysList{c} = isotopologues(Sys{c},Opt.IsoCutoff);  %#ok
  nIsotopologues(c) = numel(SysList{c});  %#ok
  logmsg(1,'    component %d: %d isotopologues',c,nIsotopologues(c));
end
nTotalComponents = sum(nIsotopologues);

if autoRange
  if nTotalComponents>1
    if isfield(Exp,'FrequencySweep') && Exp.FrequencySweep
      str = 'Exp.mwFreq = [min max] (GHz)';
    elseif isfield(Exp,'rfFreq')
      str = 'Exp.rfFreq = [min max] (MHz)';
    else
      str = 'Exp.Field = [min max] (mT)';
    end
    error('For multiple components, EasySpin cannot automatically determine a sweep range.\n Please specify the sweep range manually using %s.',str);
  end
end

if separateSpectra
  spec = [];
  if includeInverseDomain
    data_invdomain = [];
  end
else
  spec = 0;
  if includeInverseDomain
    data_invdomain = 0;
  end
end

% Initialize output structure
if thirdOutput
  info = struct;
  info.Component = [];
  info.Isotopologue = [];
  if any(nIsotopologues>1)
    info.Nucs = {};
  end
  info.Transitions = {};
  idx = 0;
end

% Loop over all components and isotopologues
for iComponent = 1:nComponents

  for iIsotopologue = 1:nIsotopologues(iComponent)

    if nTotalComponents>1
      logmsg(1,'-component %d/%d, isotopologue %d/%d-----------------------',...
        iComponent,nComponents,iIsotopologue,nIsotopologues(iComponent));
    end

    % Simulate single-isotopologue spectrum
    Sys_ = SysList{iComponent}(iIsotopologue);
    % Remove strain fields emptied by isotopologues (no strains left)
    if isfield(Sys_,'StrainPars') && isempty(Sys_.StrainPars) && ...
        isfield(Sys_,'StrainModes') && isempty(Sys_.StrainModes)
      Sys_ = rmfield(Sys_,{'StrainPars','StrainModes'});
    end
    [x,spec_,info_] = simfcn(Sys_,Exp,Opt);
    fdProvided = isfield(info_,'fd');

    % Accumulate or append spectra
    if separateSpectra
      %if isvector(spec_), catdim = 1; else, catdim = ndims(spec_)+1; end
      catdim = 1;
      spec = cat(catdim,spec,spec_*Sys_.weight);
      if includeInverseDomain && fdProvided
        data_invdomain = cat(catdim,data_invdomain,info_.fd*Sys_.weight);
      end
    else
      spec = spec + spec_*Sys_.weight;
      if includeInverseDomain && fdProvided
        data_invdomain = data_invdomain + info_.fd*Sys_.weight;
      end
    end

    if thirdOutput
      idx = idx + 1;
      info.Component = [info.Component iComponent];
      info.Isotopologue = [info.Isotopologue iIsotopologue];
      if any(nIsotopologues>1)
        if isfield(Sys_,'Nucs')
          info.Nucs{idx} = Sys_.Nucs;
        else
          info.Nucs{idx} = '';
        end
      end
      if isfield(info_,'Transitions')
        info.Transitions{idx} = info_.Transitions;
        info.nTransitions(idx) = size(info_.Transitions,1);
      end
      if isfield(info_,'nSites')
        info.nSites(idx) = info_.nSites;
      end
      if isfield(info_,'nOrientations')
        info.nOrientations(idx) = info_.nOrientations;
      end
      if isfield(info_,'resfields')
        info.resfields{idx} = info_.resfields;
      end
      if includeInverseDomain  % saffron: largest over the isotopologues
        for name = {'nRFDirections','rfRWAError'}
          if ~isfield(info_,name{1}), continue; end
          if isfield(info,name{1})
            info.(name{1}) = max(info.(name{1}),info_.(name{1}));
          else
            info.(name{1}) = info_.(name{1});
          end
        end
      end
    end

  end
end

if thirdOutput
  if numel(info.Transitions)==1
    info.Transitions = info.Transitions{1};
  end
  if isempty(info.Transitions)
    info = rmfield(info,'Transitions');
  end
  if isfield(info,'resfields') && numel(info.resfields)==1
    info.resfields = info.resfields{1};
  end
  if includeInverseDomain % for saffron: other run information of the last isotopologue
    if fdProvided
      info_.fd = data_invdomain;
    end
    info_fields = setdiff(fieldnames(info_),fieldnames(info));
    for i = 1:numel(info_fields)
      info.(info_fields{i}) = info_.(info_fields{i});
    end
  end
end

end
