function result=run_sox(input,cfg,outDir,withSimulink,caseTitle,saveDetails)
%RUN_SOX Single entry point for the four cell-state estimators.
% 四项电池状态估计的统一运行入口。
% run_sox                  Replay hppc.mat and plot the four states.
% run_sox                  回放 hppc.mat 并绘制四项状态。
% r=run_sox(file)          Replay a MAT file containing a measurement variable.
% r=run_sox(file)          回放含 measurement 变量的 MAT 文件。
% r=run_sox(X,true)        Jointly identify OCV and circuit parameters for SOX estimation.
% r=run_sox(X,true)        启用开路电压和电路参数的联合辨识，用于 SOX 估计。
% cfg=sox.config()         Set cell parameters before calling run_sox(X,cfg).
% cfg=sox.config()         调用 run_sox(X,cfg) 前设置电芯参数。
% run_sox(X,cfg,false,false) runs only MATLAB. An explicit folder exports results.
% run_sox(X,cfg,false,false) 仅运行 MATLAB。指定目录可导出结果。
% mdl=run_sox('model',X,cfg) prepares the SLX for interactive use.
% mdl=run_sox('model',X,cfg) 为交互运行准备 Simulink 模型。
if nargin<1, input=[]; end
if nargin<2, cfg=[]; end
modelOnly=(ischar(input)||isstring(input)) && isequal(string(input),"model");
if modelOnly
    input=cfg; cfg=[];
    if nargin>=3, cfg=outDir; end
end
if islogical(cfg) && isscalar(cfg)
    enable=cfg; cfg=sox.config(); cfg.p.enableRLS=enable;
end
[cfg,initial,data]=sox.config(cfg,input);
assert(~isempty(data),'SOX:Input','Supply a MAT file containing a measurement variable.');
if modelOnly
    result=bindModel(data,cfg,initial);
    return
end
if nargin<3 || isempty(outDir), outDir=false; end
if nargin<4 || isempty(withSimulink), withSimulink=true; end
if nargin<5 || isempty(caseTitle)
    caseTitle='Battery SOX estimation';
end
if nargin<6, saveDetails=false; end
s=initial;
names=signalNames();
signals=zeros(height(data),numel(names));
lookups=nan(height(data),6);
for k=1:height(data)
    iv=[data.current_A(k);data.voltage_V(k);data.temperature_C(k)];
    base=sox.BatteryECM.atTemperature(cfg.map,iv(3));
    [s.soc,obs,id,resistance,nodes] = sox.SOC(s.soc,iv,s.health,cfg.map,cfg.p);
    curve=sox.BatteryECM.localCurve(cfg.map,iv(3),nodes(:,1:3));
    [s.cap,s.health] = sox.SOH(s.cap,iv,id,base,cfg.p);
    [s.load,energy]  = sox.SOE(s.load,iv,obs,s.health,curve,cfg.p);
    power            = sox.SOP(obs,s.health,curve,cfg.p,iv(3));
    signals(k,:)=[obs;id;s.health;energy;power;resistance]';
    lookups(k,1)=base(1,1);
    if isfinite(obs(3))
        m=sox.BatteryECM.atSOC(base,obs(1));
        lookups(k,2:6)=[m(1:3),m(4)/m(3),m(4)];
    end
end
trace=[data array2table(signals,'VariableNames',names)];
trace=[trace array2table(lookups,'VariableNames', ...
    {'map_min_soc','map_OCV_V','map_R0_Ohm','map_R1_Ohm','map_C1_F','map_tau_s'})];
states=table(data.time_s,100*trace.soc_est,100*trace.soh_est,100*trace.soe_std, ...
    trace.energy_forecast_Wh,trace.sop_dis_30s_W,trace.sop_chg_30s_W, ...
    'VariableNames',{'time_s','SOC_pct','SOH_pct','SOE_pct','remaining_Wh','SOP_dis_30s_W','SOP_chg_30s_W'});
states.map_available=isfinite(trace.v_prior_V);
states.SOH_updated=logical(trace.capacity_update);
states.SOH_update_count=trace.pair_count;
difference=nan(numel(names),1);
if withSimulink
    difference=compareModel(data,cfg,initial,signals,nodes);
end
parity=table(string(names(:)),repmat(logical(withSimulink),numel(names),1),difference, ...
    'VariableNames',{'signal','simulated','max_abs_difference'});
netCurrent=sox.BatteryECM.effectiveCurrent(data.current_A,cfg.p.etaCharge);
trace.soc_Ah=cfg.p.initialSOC-[0;cumsum(netCurrent(1:end-1))]*cfg.p.Ts/(3600*cfg.p.initial_Ah);
trace.soc_error_pp=100*(trace.soc_est-reference(trace,'soc_ref'));
metrics=score(trace,cfg);
result=struct('states',states,'trace',trace,'metrics',metrics,'parity',parity,'cfg',cfg,'folder',outDir);
% The final knot tables have the same row/column order as the input calibration.
% 最终节点表与载入的标定表采用相同的行列顺序。
gridSize=size(cfg.map.r0_Ohm);
result.onlineMap=struct('soc',cfg.map.soc,'temperature_C',cfg.map.temperature_C, ...
    'r0_Ohm',reshape(nodes(:,1),gridSize),'r1_Ohm',reshape(nodes(:,2),gridSize), ...
    'c1_F',reshape(nodes(:,3),gridSize),'tau_s',reshape(nodes(:,2).*nodes(:,3),gridSize), ...
    'r0_id_Ohm',reshape(nodes(:,4),gridSize),'r1_id_Ohm',reshape(nodes(:,5),gridSize), ...
    'c1_id_F',reshape(nodes(:,6),gridSize),'tau_id_s',reshape(nodes(:,5).*nodes(:,6),gridSize), ...
    'r0_updates',reshape(nodes(:,7),gridSize),'r1_updates',reshape(nodes(:,8),gridSize), ...
    'c1_updates',reshape(nodes(:,9),gridSize));
exporting=~isequal(outDir,false);
if exporting
    if ~isfolder(outDir), mkdir(outDir); end
    writetable(states,fullfile(outDir,'states.csv')); writetable(metrics,fullfile(outDir,'metrics.csv'));
    if saveDetails
        writetable(trace,fullfile(outDir,'timeseries.csv'));
        writetable(parity,fullfile(outDir,'matlab_simulink_parity.csv'));
    end
end
if nargout==0 || exporting
    drawStates(states,char(caseTitle),nargout==0,outDir);
end
end

function difference=compareModel(data,cfg,initial,expected,nodes)
[~,input]=bindModel(data,cfg,initial);
% With default Simulink settings, build in a temporary working directory.
% 使用 Simulink 默认设置时，在临时工作目录中构建。
% A user-selected cache directory remains under Simulink's own control.
% 用户指定的缓存目录仍由 Simulink 管理。
workingDir=pwd;
if strcmpi(workingDir,fileparts(mfilename('fullpath')))
    cache=fullfile(tempdir,'LIB-bms-SOX-estimation',version('-release'));
    if ~isfolder(cache), mkdir(cache); end
    restore=onCleanup(@() cd(workingDir)); %#ok<NASGU>
    cd(cache);
end
out=sim(input);
finalNodes=out.get('soxNodes');
actual=squeeze(finalNodes.Data);
assert(isequal(size(actual),size(nodes)) && all(isfinite(actual(:))) && ...
    all(abs(actual(:)-nodes(:))<=1e-9*max(1,abs(nodes(:)))) && isequal(actual(:,7:9),nodes(:,7:9)), ...
    'SOX:NodeParity','Final MATLAB/Simulink circuit parameters differ.');
log=out.get('soxLog');
n=height(data);
assert(numel(log.Time)==n && max(abs(log.Time(:)-data.time_s))<max(1e-8,cfg.p.Ts*1e-7), ...
    'SOX:SimTime','Simulation time grid differs from the input.');
if log.IsTimeFirst, y=reshape(log.Data,n,[]); else, y=reshape(log.Data,[],n)'; end
assert(isequal(size(y),size(expected)) && ~any(isinf(y(:))) && isequal(isnan(y),isnan(expected)), ...
    'SOX:SimOutput','Invalid simulation output.');
% The comparison above checks that missing values occur at the same indices.
% 上面的检查已确认两组输出的缺失值位置相同。
delta=abs(y-expected); delta(isnan(delta))=0;
difference=max(delta,[],1)';
scale=max(1,abs(expected));
scale(isnan(expected))=1;
assert(all(delta(:)<1e-7*scale(:)),'SOX:Parity','MATLAB/Simulink mismatch: %.8g.',max(difference));
end


function [model,simulation]=bindModel(data,cfg,s)
variables=struct('calMap',cfg.map,'tune',cfg.p,'socState0',s.soc,'cap0',s.cap, ...
    'health0',s.health,'load0',s.load,'Ts',cfg.p.Ts,'tEnd',data.time_s(end), ...
    'measurement',[data.time_s data.current_A data.voltage_V data.temperature_C]);
model='SOX_JointEstimator';
file=fullfile(fileparts(mfilename('fullpath')),[model '.slx']);
if ~bdIsLoaded(model)
    load_system(file);
else
    loaded=get_param(model,'FileName');
    assert(isempty(loaded) || strcmpi(loaded,file),'SOX:ModelPath', ...
        'A copy of this model from a different folder is already open.');
end
if nargout>1
    simulation=Simulink.SimulationInput(model);
    for name=fieldnames(variables)'
        simulation=simulation.setVariable(name{1},variables.(name{1}),'Workspace',model);
    end
else
    workspace=get_param(model,'ModelWorkspace');
    for name=fieldnames(variables)'
        assignin(workspace,name{1},variables.(name{1}));
    end
end
end


function names=signalNames()
% The stored vector has the same order in the MATLAB replay and model log.
% MATLAB 回放向量和模型日志采用相同的信号顺序。
names={'soc_est','up_ekf_V','v_prior_V','v_post_V','innovation_V','r0_used_Ohm', ...
    'ocv_id_V','r0_id_Ohm','up_id_V','excited','rest_s','capacity_Ah', ...
    'soh_est','anchor_voltage_V','capacity_update','ocv_anchor','pair_start_soc','net_Ah','pair_count', ...
    'soe_std','energy_std_Wh','energy_full_std_Wh','energy_forecast_Wh','forecast_load_W', ...
    'cutoff_soc_std','cutoff_soc_forecast'};
patterns={'i_dis_%ds_A','i_chg_%ds_A','sop_dis_%ds_W','sop_chg_%ds_W', ...
    'vmin_dis_%ds_V','vmax_chg_%ds_V','limit_dis_%ds','limit_chg_%ds'};
for h=sox.BatteryECM.PulseSeconds
    for j=1:numel(patterns), names{end+1}=sprintf(patterns{j},h); end %#ok<AGROW>
end
names=[names,{'r0_blend_Ohm','r1_id_Ohm','r1_blend_Ohm','r1_updated','tau_blend_s', ...
    'soc_knot','temperature_knot_C','r0_node_Ohm','r1_node_Ohm','c1_id_F','tau_id_s'}];
end

function metrics=score(t,cfg)
% Only independently provided references contribute samples to a state error.
% 仅对有独立参考值的采样计算状态误差。
z=reference(t,'soc_ref'); health=reference(t,'soh_ref');
key=["terminal_voltage_prior";"terminal_voltage_post";"SOC_joint";"SOC_Ah";"SOH_capacity"; ...
    "capacity";"R0_applied";"SOE_standard";"energy_standard";"energy_forecast"];
unit=["mV";"mV";"pp";"pp";"pp";"Ah";"mOhm";"pp";"Wh";"Wh"];
e={1000*(t.v_prior_V-t.voltage_V);1000*(t.v_post_V-t.voltage_V);100*(t.soc_est-z); ...
    100*(t.soc_Ah-z);100*(t.soh_est-health);t.capacity_Ah-cfg.p.fresh_Ah*health; ...
    1000*(t.r0_used_Ohm-reference(t,'r0_ref_Ohm'));100*(t.soe_std-reference(t,'soe_std_ref')); ...
    t.energy_std_Wh-reference(t,'energy_std_ref_Wh');t.energy_forecast_Wh-reference(t,'energy_ref_Wh')};
for h=sox.BatteryECM.PulseSeconds
    for dir=["dis","chg"]
        label=sprintf('sop_%s_%ds',dir,h);
        key(end+1,1)=string(label);
        unit(end+1,1)="W";
        e{end+1,1}=t.([label '_W'])-reference(t,[label '_ref_W']);
    end
end
stats=nan(numel(key),6);
for j=1:numel(key)
    x=e{j};
    y=x(isfinite(x));
    stats(j,1)=numel(y);
    if ~isempty(y)
        stats(j,2:5)=[mean(y),mean(abs(y)),sqrt(mean(y.^2)),max(abs(y))];
        stats(j,6)=x(end);
    end
end
metrics=[table(key,unit,'VariableNames',{'metric','unit'}) ...
    array2table(stats,'VariableNames',{'n','bias','MAE','RMSE','max_abs','final_error'})];
end

function x=reference(t,name)
if ismember(name,t.Properties.VariableNames)
    x=t.(name);
else
    x=nan(height(t),1);
end
end
 
function drawStates(s,titleText,visible,folder)
visibility='off'; if visible, visibility='on'; end
fig=figure('Name',titleText,'Color','w','Visible',visibility,'Position',[100 100 1200 720]);
if ~visible, closer=onCleanup(@() close(fig)); end %#ok<NASGU>
layout=tiledlayout(fig,2,2,'TileSpacing','compact'); title(layout,titleText);
values={s.SOC_pct,s.SOH_pct,s.SOE_pct,[s.SOP_dis_30s_W s.SOP_chg_30s_W]};
titles={'SOC','Capacity SOH','SOE and remaining energy','30 s SOP'};
units={'%','%','Standard SOE (%)','W'};
for j=1:4
    ax=nexttile(layout);
    if j==3, yyaxis(ax,'left'); end
    plot(ax,s.time_s,values{j},'LineWidth',1.25);
    ylabel(ax,units{j});
    if j==3
        yyaxis(ax,'right');
        plot(ax,s.time_s,s.remaining_Wh,'LineWidth',1.25);
        ylabel(ax,'Forecast remaining energy (Wh)');
    end
    grid(ax,'on'); title(ax,titles{j}); xlabel(ax,'Time (s)');
end
legend(ax,{'Discharge','Charge'},'Location','best');
if ~isequal(folder,false), exportgraphics(fig,fullfile(folder,'sox_overview.png'),'Resolution',150); end
end

