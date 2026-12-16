% eprconvert  Frequency/field/g value conversion utility
%
%   eprconvert
%
%   Opens a window for converting frequencies and magnetic fields to other
%   units, and for calculating one of frequency, field and g value from the
%   other two, using the resonance condition
%
%      planck*frequency = bmagn*g*field
%
%   Frequency units are MHz, GHz, cm^-1, meV and µeV, field units are mT, T,
%   G and kG. Type a value and select its unit, then click the colored button next
%   to the quantity to calculate it from the other two. The X, Q and W
%   buttons set typical frequencies, the ge button sets the g value of the
%   free electron, and the ✕ buttons clear the values.

function eprconvert()

% Raise an existing window, so there is only one
figTag = 'eprconvertFigure';
hFig = findall(groot,'Type','figure','Tag',figTag);
if ~isempty(hFig)
  figure(hFig);
  return
end

% Units and their values in SI units (Hz and T)
freqUnits = {'MHz','GHz','cm^-1','meV','µeV'};
freqScale = [1e6 1e9 100*clight [1e-3 1e-6]*echarge/planck];
fieldUnits = {'mT','T','G','kG'};
fieldScale = [1e-3 1 1e-4 1e-1];

% Typical microwave frequencies (Hz)
bands = {'X','Q','W'};
bandFreq = [9.8e9 34e9 94e9];

% Current values, in Hz, T and unitless; empty if not set
freq = 9.8e9;
field = [];
g = gfree;


% Figure and layout
%-------------------------------------------------------------------------------
hFig = uifigure('Visible','off','Tag',figTag,...
  'Name','Frequency, field and g value conversion','Resize','off');
hFig.Position(3:4) = [660 214];
mainGrid = uigridlayout(hFig,[7 3],'RowHeight',{24,22,18,18,18,18,18},...
  'ColumnWidth',{220,'1x','1x'},'ColumnSpacing',20,'RowSpacing',6);

% Headers: calculation button, name, and buttons for preset values
nPresets = [numel(bands) 0 1];
headerGrid = gobjects(1,3);
for c = 1:3
  headerGrid(c) = uigridlayout(mainGrid,[1 2+nPresets(c)],'Padding',[0 0 0 0],...
    'ColumnSpacing',4,'ColumnWidth',[{24,'1x'} repmat({28},1,nPresets(c))]);
end
calcButton(headerGrid(1),'Frequency',[0.4 0.6 1],@calcFreq);
calcButton(headerGrid(2),'Magnetic field',[1 0.85 0],@calcField);
calcButton(headerGrid(3),'g value',[0.2 0.85 0.2],@calcg);
for b = 1:numel(bands)
  uibutton(headerGrid(1),'Text',bands{b},'Tooltip',[bands{b} ' band'],...
    'ButtonPushedFcn',@(~,~)setFreq(bandFreq(b)));
end
uibutton(headerGrid(3),'Text','ge','Tooltip','free-electron g value',...
  'ButtonPushedFcn',@(~,~)setg(gfree));

% Value fields, with units for frequency and field, and clear buttons
hasUnits = [true true false];
editGrid = gobjects(1,3);
for c = 1:3
  editGrid(c) = uigridlayout(mainGrid,[1 2+hasUnits(c)],'Padding',[0 0 0 0],...
    'ColumnSpacing',4,'ColumnWidth',[{'1x'} repmat({70},1,hasUnits(c)) {24}]);
end
hFreqEdit = uieditfield(editGrid(1),'ValueChangedFcn',@(~,~)freqEdited());
hFreqUnit = uidropdown(editGrid(1),'Items',freqUnits,'ItemsData',freqScale,...
  'Value',1e9,'ValueChangedFcn',@(~,~)updateDisplay());
clearButton(editGrid(1),'frequency',@setFreq);
hFieldEdit = uieditfield(editGrid(2),'ValueChangedFcn',@(~,~)fieldEdited());
hFieldUnit = uidropdown(editGrid(2),'Items',fieldUnits,'ItemsData',fieldScale,...
  'Value',1e-3,'ValueChangedFcn',@(~,~)updateDisplay());
clearButton(editGrid(2),'field',@setField);
hgEdit = uieditfield(editGrid(3),'ValueChangedFcn',@(~,~)gEdited());
clearButton(editGrid(3),'g value',@setg);

% Lists of frequency and field in all units
hFreqList = gobjects(1,numel(freqUnits));
for k = 1:numel(freqUnits)
  hFreqList(k) = uilabel(mainGrid);
  hFreqList(k).Layout.Row = 2+k;
  hFreqList(k).Layout.Column = 1;
end
hFieldList = gobjects(1,numel(fieldUnits));
for k = 1:numel(fieldUnits)
  hFieldList(k) = uilabel(mainGrid);
  hFieldList(k).Layout.Row = 2+k;
  hFieldList(k).Layout.Column = 2;
end

updateDisplay();
movegui(hFig,'center');
hFig.Visible = 'on';


% Helper functions
%-------------------------------------------------------------------------------
  function calcButton(parent,name,color,callback)
    uibutton(parent,'Text','>','BackgroundColor',color,'FontWeight','bold',...
      'Tooltip',['calculate ' lower(name) ' from the other two values'],...
      'ButtonPushedFcn',@(~,~)callback());
    uilabel(parent,'Text',name,'FontWeight','bold');
  end

  function clearButton(parent,name,setter)
    uibutton(parent,'Text','✕','Tooltip',['clear ' name],...
      'ButtonPushedFcn',@(~,~)setter([]));
  end

  function calcFreq()
    if ~missing(field,'field',g,'g value')
      setFreq(bmagn*g*field/planck);
    end
  end

  function calcField()
    if ~missing(freq,'frequency',g,'g value')
      setField(planck*freq/(bmagn*g));
    end
  end

  function calcg()
    if ~missing(freq,'frequency',field,'field')
      setg(planck*freq/(bmagn*field));
    end
  end

  function isMissing = missing(value1,name1,value2,name2)
    isMissing = isempty(value1) || isempty(value2);
    if isMissing
      uialert(hFig,sprintf('Enter a %s and a %s first.',name1,name2),...
        'Missing value','Icon','warning');
    end
  end

  % Values typed into the edit fields, in the selected units
  function freqEdited()
    setFreq(readValue(hFreqEdit)*hFreqUnit.Value);
  end

  function fieldEdited()
    setField(readValue(hFieldEdit)*hFieldUnit.Value);
  end

  function gEdited()
    setg(readValue(hgEdit));
  end

  function setFreq(value)
    freq = value;
    updateDisplay();
  end

  function setField(value)
    field = value;
    updateDisplay();
  end

  function setg(value)
    g = value;
    updateDisplay();
  end

  function updateDisplay()
    hFreqEdit.Value = sprintf('%g',freq/hFreqUnit.Value);
    hFieldEdit.Value = sprintf('%g',field/hFieldUnit.Value);
    hgEdit.Value = sprintf('%g',g);
    for iUnit = 1:numel(freqUnits)
      hFreqList(iUnit).Text = valueString(freq/freqScale(iUnit),freqUnits{iUnit});
    end
    for iUnit = 1:numel(fieldUnits)
      hFieldList(iUnit).Text = valueString(field/fieldScale(iUnit),fieldUnits{iUnit});
    end
  end

end

%-------------------------------------------------------------------------------
% Number typed into an edit field; empty if not a number
function value = readValue(hEdit)
value = str2double(hEdit.Value);
if isnan(value)
  value = [];
end
end

function str = valueString(value,unit)
if isempty(value)
  str = '';
else
  str = sprintf('%g %s',value,unit);
end
end
