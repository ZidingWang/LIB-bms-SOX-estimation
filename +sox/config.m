function [cfg,state,data] = config(cfg,input)
%CONFIG Load calibration maps and prepare the SOC, SOH, SOE and SOP estimators.
% 加载标定表并初始化 SOC、SOH、SOE 和 SOP 估计器。
% cfg=sox.config() loads cell_maps/ with SOC rows and temperature columns.
% cfg=sox.config() 读取 cell_maps/ 下的二维表，行是 SOC，列是温度。
% cfg=sox.config(folder) loads four maps from a different calibration folder.
% cfg=sox.config(folder) 从指定目录加载四张标定表。
root=fileparts(fileparts(mfilename('fullpath')));
if nargin==0 || isempty(cfg) || ischar(cfg) || isstring(cfg)
    source=fullfile(root,'cell_maps');
    if nargin>0 && (ischar(cfg) || isstring(cfg)), source=cfg; end
    cfg=struct('map',readMaps(source));
    % Infer sample time from supplied timestamps. The default is one second.
    % 有时间戳时从记录推算采样周期，默认一秒。
    p.Ts = 1;
    % Default fresh-cell and initial capacity in ampere-hours.
    % 默认的新鲜容量和初始容量，单位为安时。
    p.fresh_Ah = 20.60;
    p.initial_Ah = 20.60;
    % Default initial SOC for the observer.
    % 观测器使用的默认初始 SOC。
    p.initialSOC = 0.80;
    p.initialUp_V = 0;
    % Effective ampere-hours per ampere-hour of charging.
    % 每充入一安时对应的有效安时量。
    p.etaCharge = 1;
    % RLS forgetting factor at a one-second sampling interval.
    % 一秒采样间隔下的 RLS 遗忘因子。
    p.lambdaAt1s = 0.98;
    p.excitationWindow_s = 12;
    p.excitationStd_A = 3;
    p.restCurrent_A = 0.25;
    p.anchorRest_s = 150;
    % Minimum SOC separation between capacity anchors.
    % 两个容量锚点之间所需的最小 SOC 间隔。
    p.anchorSpan = 0.25;
    % Minimum local OCV slope per unit SOC at an anchor.
    % 锚点处每单位 SOC 对应的最小局部 OCV 斜率。
    p.minSlope_V = 0.15;
    % Minimum history in the current node before accepting a joint fit.
    % 接收联合辨识结果前，当前节点需要积累的最短历史长度。
    p.dynamicDwell_s = 25;
    % Minimum time between attempts to accept a dynamic anchor.
    % 尝试接受动态锚点的最短时间间隔。
    p.dynamicCooldown_s = 60;
    p.dynamicMaxResidual_V = 0.005;
    p.dynamicMaxRate_Vps = 0.001;
    p.minCapacityRatio = 0.5;
    p.maxCapacityRatio = 1.12;
    p.initialSOCStd = 0.06;
    p.initialUpStd_V = 0.010;
    % Process noise standard deviations are specified per square root of a second.
    % 过程噪声标准差以每平方根秒为单位。
    p.processSOCStd = 4e-5;
    p.processUpStd_V = 3e-4;
    p.voltageStd_V = 0.0035;
    p.enableRLS = 0;
    p.alphaR = 0.9;
    p.rlsMaxRelativeChange = 0.5;
    p.voltageMin_V = 2.5;
    p.voltageMax_V = 4.2;
    p.socMin = 0;
    p.socMax = 1;
    p.chargeLimit_A = 40;
    p.dischargeLimit_A = 100;
    p.standardCurrent_A = 10;
    p.capacityTemperature_C = 25;
    p.capacityTemperatureBand_C = 3;
    p.chargeAllowedAbove_C = 0;
    p.initialForecast_W = 37;
    p.forecastWindow_Wh = 3;
    p.forecastWeight = 0.5;
    p.energySocStep = 0.01;
    cfg.p = p;
    % For records without temperature, use 25 C clipped to the calibration range.
    % 无温度记录时使用 25 摄氏度，并限制在标定温度范围内。
    cfg.temperature_C = min(max(25,cfg.map.temperature_C(1)),cfg.map.temperature_C(end));
    % Use -1 for input files that define charging current as positive.
    % 输入文件以充电为正时设为 -1。
    cfg.inputCurrentSign = 1;
end
flag=cfg.p.enableRLS; alpha=cfg.p.alphaR; jumpLimit=cfg.p.rlsMaxRelativeChange;
assert((islogical(flag) || isnumeric(flag)) && isreal(flag) && isscalar(flag) && ...
    (flag==0 || flag==1),'SOX:RLS','enableRLS must be true/false or 1/0.');
assert(isnumeric(alpha) && isreal(alpha) && isscalar(alpha) && isfinite(alpha) && ...
    alpha>=0 && alpha<=1,'SOX:RLS','alphaR must be a finite common R0/R1/C1 map weight in [0,1].');
assert(isnumeric(jumpLimit) && isreal(jumpLimit) && isscalar(jumpLimit) && ...
    isfinite(jumpLimit) && jumpLimit>=0,'SOX:RLS','rlsMaxRelativeChange must be finite and nonnegative.');
cfg.p.enableRLS=double(flag); cfg.p.alphaR=double(alpha);
cfg.p.rlsMaxRelativeChange=double(jumpLimit);
validateMaps(cfg.map);
data=[];
if nargin>=2 && ~isempty(input)
    [data,cfg]=readRecord(input,cfg);
elseif nargout>=3 && isfile(fullfile(root,'hppc.mat'))
    [data,cfg]=readRecord(fullfile(root,'hppc.mat'),cfg);
end
if nargout<2, return; end
p = cfg.p;
temperature=cfg.temperature_C;
if isfield(cfg,'initialTemperature_C'), temperature=cfg.initialTemperature_C; end
% SOC EKF stores z, Up, covariance entries, previous current and a sample flag.
% SOC 扩展卡尔曼滤波器保存 z、Up、协方差分量、上一拍电流和采样标志。
ekf = [p.initialSOC;p.initialUp_V;p.initialSOCStd^2;0;p.initialUpStd_V^2;0;0];
% Capacity state stores Q, net Ah, previous I, anchor SOC and Ah, and rest and history flags.
% 容量状态保存 Q、净安时量、上一拍电流、锚点 SOC 和安时量，以及静置和历史标志。
% It also stores the accepted pair count, previous identified OCV and anchor timer.
% 容量状态还保存已接受的锚点对数、上一拍辨识 OCV 和锚点计时。
state.cap = [p.initial_Ah;0;0;p.initialSOC;0;0;0;0;0;NaN;0];
state.health = [p.initial_Ah;p.initial_Ah/p.fresh_Ah;NaN;0;0;p.initialSOC;0;0];
state.load = [p.initialForecast_W;0;0;0;0];
% Store the local regression state followed by one parameter record per calibration node.
% 存放当前节点的回归状态，随后是各标定节点的电路参数记录。
nodes=sox.BatteryECM.initialNodes(cfg.map);
state.soc=[ekf;temperature;zeros(28,1);nodes(:)];
end

function m=readMaps(source)
assert(isfolder(source),'SOX:Map','Supply a calibration directory containing the four map CSV files.');
fields={'ocv_V','r0_Ohm','r1_Ohm','c1_F'};
files={'ocv.csv','r0.csv','r1.csv','c1.csv'};
for k=1:numel(fields)
    file=fullfile(source,files{k});
    d=readtable(file,'ReadVariableNames',true,'VariableNamingRule','preserve');
    part=readGridMap(d,fields{k},file);
    if k==1
        m=part;
    else
        assert(isequal(m.soc,part.soc) && isequal(m.temperature_C,part.temperature_C), ...
            'SOX:Map','SOC and temperature nodes in %s must match ocv.csv.',file);
        m.(fields{k})=part.(fields{k});
    end
end
end

function m=readGridMap(d,field,file)
headers=d.Properties.VariableNames;
assert(width(d)>=2 && strcmp(headers{1},'soc'), ...
    'SOX:Map','Start %s with soc followed by numeric Celsius column headers.',file);
temperatures=str2double(headers(2:end));
assert(isreal(temperatures) && all(isfinite(temperatures)), ...
    'SOX:Map','Temperature headers in %s must be finite Celsius values.',file);
assert(all(varfun(@isnumeric,d,'OutputFormat','uniform')), ...
    'SOX:Map','SOC and calibration values in %s must be numeric.',file);
% Sort each axis before matching it to the other maps.
% 对两条坐标轴分别排序后，再与其他标定表核对节点。
[m.soc,rows]=sort(d.soc);
[m.temperature_C,columns]=sort(temperatures);
m.(field)=d{rows,columns+1};
end

function validateMaps(m)
assert(isstruct(m) && isscalar(m),'SOX:Map','Use the four SOC-temperature calibration maps.');
z=m.soc; T=m.temperature_C; dims=[numel(z) numel(T)];
assert(iscolumn(z) && numel(z)>=2 && all(isfinite(z)) && isreal(z) && ...
    z(1)==0 && z(end)==1 && all(diff(z)>0) && isrow(T) && ~isempty(T) && ...
    isreal(T) && all(isfinite(T)) && all(diff(T)>0),'SOX:Map','Invalid SOC or temperature knots.');
for key={'ocv_V','r0_Ohm','r1_Ohm','c1_F'}
    v=m.(key{1});
    assert(isa(v,'double') && isreal(v) && isequal(size(v),dims),'SOX:Map','Invalid map size or type.');
    if ~strcmp(key{1},'ocv_V')
        assert(all(isfinite(v(:)) & v(:)>0),'SOX:Map','R0, R1 and C1 must be positive and finite.');
    end
end
for k=1:numel(T)
    v=m.ocv_V(:,k); first=find(~isnan(v),1);
    assert(~isempty(first) && first<numel(z) && all(isfinite(v(first:end))) && ...
        all(v(first:end)>0) && all(diff(v(first:end))>0),'SOX:Map', ...
        'Each OCV column needs a contiguous increasing curve; only lower SOC knots may be missing.');
end
end

function [d,cfg] = readRecord(input,cfg)
% Read time-aligned, uniform samples and preserve pulse edge timing.
% 读取时间对齐的等间隔采样，同时保留脉冲边沿时刻。
if ischar(input) || isstring(input)
    [~,~,extension]=fileparts(input);
    if strcmpi(extension,'.mat')
        saved=load(input,'measurement');
        assert(isfield(saved,'measurement') && (istable(saved.measurement) || isnumeric(saved.measurement)), ...
            'SOX:Input','The MAT file must contain a measurement table or numeric matrix.');
        input=saved.measurement;
    end
end
if istable(input)
    d = input;
elseif isnumeric(input)
    labels={'time_s','current_A','voltage_V','temperature_C'};
    assert(isreal(input) && ismatrix(input) && ismember(size(input,2),2:4),'SOX:Input', ...
        'Use [I,V], [t,I,V] or [t,I,V,T].');
    if size(input,2)==2, labels=labels(2:3); else, labels=labels(1:size(input,2)); end
    d=array2table(double(input),'VariableNames',labels);
else
    d = readtable(input,'VariableNamingRule','preserve');
end
if ~ismember('time_s',d.Properties.VariableNames)
    d.time_s=(0:height(d)-1)'*cfg.p.Ts;
end
if ~ismember('temperature_C',d.Properties.VariableNames)
    d.temperature_C=repmat(cfg.temperature_C,height(d),1);
end
names = d.Properties.VariableNames;
for name = {'time_s','current_A','voltage_V'}
    assert(ismember(name{1},names),'SOX:Input','Missing required column %s.',name{1});
    x = d.(name{1});
    assert(isnumeric(x) && isreal(x) && iscolumn(x) && all(isfinite(x)),'SOX:Input', ...
        '%s must be a finite numeric column.',name{1});
end
assert(height(d)>=2,'SOX:Time','At least two samples are required.');
t = double(d.time_s)-double(d.time_s(1));
dt = diff(t);
Ts = median(dt);
assert(Ts>0 && all(dt>0) && max(abs(dt-Ts))<=max(1e-8,Ts*1e-5), ...
    'SOX:Time','Time must be increasing and uniform. Align I (ZOH) and V to the same clock before import.');
assert(ismember(cfg.inputCurrentSign,[-1 1]),'SOX:Sign','inputCurrentSign must be +1 or -1.');
d.time_s = (0:height(d)-1)'*Ts;
d.current_A = double(d.current_A)*cfg.inputCurrentSign;
d.voltage_V = double(d.voltage_V);
cfg.inputCurrentSign = 1;
cfg.p.Ts = Ts;
extraRefs={'soe_std_ref','energy_std_ref_Wh','energy_ref_Wh'};
for h=sox.BatteryECM.PulseSeconds
    extraRefs=[extraRefs,{sprintf('sop_dis_%ds_ref_W',h),sprintf('sop_chg_%ds_ref_W',h)}]; %#ok<AGROW>
end
for name = [{'soc_ref','soh_ref','r0_ref_Ohm'},extraRefs]
    if ismember(name{1},names)
        x = d.(name{1});
        assert(isnumeric(x) && isreal(x) && iscolumn(x) && all(isfinite(x)|isnan(x)), ...
            'SOX:Reference','Invalid reference column %s.',name{1});
        if ismember(name{1},{'soc_ref','soe_std_ref'})
            assert(all(isnan(x)|(x>=0 & x<=1)),'SOX:Reference','%s must be a fraction in [0,1].',name{1});
        elseif strcmp(name{1},'soh_ref')
            assert(all(isnan(x)|(x>0 & x<=1.5)),'SOX:Reference','soh_ref must be a capacity fraction.');
        elseif strcmp(name{1},'r0_ref_Ohm')
            assert(all(isnan(x)|x>0),'SOX:Reference','r0_ref_Ohm must be positive.');
        elseif startsWith(name{1},'sop_chg')
            assert(all(isnan(x)|x<=0),'SOX:Reference','Charging SOP references use signed watts (<=0).');
        else
            assert(all(isnan(x)|x>=0),'SOX:Reference','%s must be nonnegative.',name{1});
        end
    end
end
T=d.temperature_C; axis=cfg.map.temperature_C;
assert(isnumeric(T) && isreal(T) && iscolumn(T) && all(isfinite(T)) && ...
    all(T>=axis(1) & T<=axis(end)),'SOX:Temperature', ...
    'Temperature outside the calibrated range [%g,%g] degC.',axis(1),axis(end));
d.temperature_C=double(T);
cfg.initialTemperature_C=d.temperature_C(1);
keep=[{'time_s','current_A','voltage_V','soc_ref','soh_ref','r0_ref_Ohm','temperature_C'},extraRefs];
d=d(:,keep(ismember(keep,names)));
p = cfg.p;
numericValues = struct2cell(p);
assert(all(cellfun(@(x) isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x),numericValues)), ...
    'SOX:Tuning','Observer settings must be finite real scalars.');
assert(p.initialSOC>=0 && p.initialSOC<=1 && p.fresh_Ah>0 && p.initial_Ah>0 && ...
    p.etaCharge>0 && p.etaCharge<=1 && p.lambdaAt1s>0 && p.lambdaAt1s<=1 && ...
    p.minCapacityRatio>0 && p.maxCapacityRatio>p.minCapacityRatio && ...
    p.capacityTemperatureBand_C>=0 && p.anchorSpan>0 && p.anchorSpan<=1 && p.minSlope_V>=0 && p.anchorRest_s>0 && ...
    p.dynamicDwell_s>0 && p.dynamicCooldown_s>0 && ...
    p.dynamicMaxResidual_V>0 && p.dynamicMaxRate_Vps>0 && ...
    p.restCurrent_A>=0 && p.excitationWindow_s>0 && p.excitationStd_A>0 && ...
    p.voltageStd_V>0 && p.initialSOCStd>=0 && ...
    p.initialUpStd_V>=0 && p.processSOCStd>=0 && p.processUpStd_V>=0,'SOX:Tuning','Invalid observer settings.');
assert(p.voltageMax_V>p.voltageMin_V && p.voltageMin_V>0 && ...
    p.socMin>=0 && p.socMin<p.socMax && p.socMax<=1 && ...
    p.chargeLimit_A>=0 && p.dischargeLimit_A>=0 && p.standardCurrent_A>0 && ...
    p.initialForecast_W>0 && p.forecastWindow_Wh>0 && p.forecastWeight>0 && p.forecastWeight<=1 && ...
    p.energySocStep>=1e-4 && p.energySocStep<=1,'SOX:Capability','Invalid SOE or SOP settings.');
end
