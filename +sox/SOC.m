function [next,obs,id,resistance,nodes] = SOC(state,iv,previousHealth,maps,p)
%#codegen
% One-RC EKF and joint circuit identification on the current calibration node.
% 一阶 RC 扩展卡尔曼滤波及当前标定节点的电路参数联合辨识。
n = numel(maps.r0_Ohm);
nodes = reshape(state(37:end),n,9);
i = iv(1);
v = iv(2);
T = iv(3);
z = state(1);
up = state(2);
iPrev = state(6);
hasPrev = state(7) ~= 0;
P = [state(3) state(4); state(4) state(5)];
base = sox.BatteryECM.atTemperature(maps,T);
curve = sox.BatteryECM.localCurve(maps,T,nodes(:,1:3));
previousCurve = curve;
if hasPrev && state(8) ~= T
    previousCurve = sox.BatteryECM.localCurve(maps,state(8),nodes(:,1:3));
end
if hasPrev
    [m,dm] = sox.BatteryECM.atSOC(previousCurve,z);
    a = exp(-p.Ts/m(4));
    da = a*p.Ts*dm(4)/m(4)^2;
    F = [1 0; da*(up-m(3)*iPrev)+(1-a)*dm(3)*iPrev a];
    z = min(1,max(0,z-sox.BatteryECM.effectiveCurrent(iPrev,p.etaCharge)*p.Ts/(3600*previousHealth(1))));
    up = a*up+(1-a)*m(3)*iPrev;
    P = F*P*F'+diag([p.processSOCStd^2 p.processUpStd_V^2])*p.Ts;
end
P(2,1) = P(1,2);
if z < base(1,1)
    next = [z;up;P(1,1);P(1,2);P(2,2);i;1;T;zeros(28,1);nodes(:)];
    obs = [z;up;NaN;NaN;NaN;NaN];
    id = [NaN;NaN;NaN;0;0];
    resistance = [nan(3,1);0;nan(7,1)];
    return
end

% Use the circuit parameters available before the current voltage measurement.
% 电压先验预测使用当前端电压观测到来前的电路参数。
priorZ = z;
[m,dm] = sox.BatteryECM.atSOC(curve,priorZ);
vPred = m(1)-up-i*m(2);
innov = v-vPred;
H = [dm(1)-i*dm(2) -1];
noise = p.voltageStd_V^2;
K = (P*H')/(H*P*H'+noise);
z = min(1,max(base(1,1),priorZ+K(1)*innov));
up = up+K(2)*innov;
J = eye(2)-K*H;
P = J*P*J'+(K*K')*noise;
P = (P+P')/2;
post = sox.BatteryECM.atSOC(curve,z);
obs = [z;up;vPred;post(1)-up-i*post(2);innov;m(2)];

[key,js,jt] = sox.BatteryECM.nearestNode(maps,z,T);
rest = 0;
if hasPrev && abs(iPrev) <= p.restCurrent_A && abs(i) <= p.restCurrent_A
    rest = state(12)+p.Ts;
end
shiftedV = 0;
trendSOC = priorZ;
meanI = i;
varI = 0;
fit = zeros(22,1);
identified = nan(1,3);
ocvId = NaN;
upId = NaN;
validOCV = false;
accepted = false(1,3);
if p.enableRLS
    sameNode = hasPrev && key == state(13) && key == sox.BatteryECM.nearestNode(maps,priorZ,T);
    if sameNode
        trendSOC = state(14)-sox.BatteryECM.effectiveCurrent(iPrev,p.etaCharge)*p.Ts/(3600*previousHealth(1));
    end
    % Advance the OCV baseline with current only while collecting a local fit.
    % 节点内辨识数据积累期间，仅用电流积分推进 OCV 基准。
    baseline = sox.BatteryECM.atSOC(base,trendSOC);
    shiftedV = v-baseline(1);
    if sameNode
        w = 1-exp(-p.Ts/p.excitationWindow_s);
        delta = i-state(10);
        meanI = state(10)+w*delta;
        varI = (1-w)*(state(11)+w*delta^2);
        phi = [1;state(9);i;iPrev];
        [fit,estimate] = circuitRLS(state(15:36),phi,shiftedV,baseline(1),varI,p);
        % Screen each RC parameter against its own last accepted value.
        % 每个电路参数与该节点上一次有效值分别比较。
        candidate = estimate(2:4);
        previous = nodes(key,4:6);
        accepted = isfinite(candidate) & (abs(candidate-previous) <= p.rlsMaxRelativeChange*previous);
        if any(accepted)
            calibrated = [maps.r0_Ohm(key),maps.r1_Ohm(key),maps.c1_F(key)];
            blended = p.alphaR*calibrated+(1-p.alphaR)*candidate;
            columns = find(accepted);
            nodes(key,columns) = blended(columns);
            nodes(key,columns+3) = candidate(columns);
            nodes(key,7:9) = nodes(key,7:9)+double(accepted);
            curve = sox.BatteryECM.localCurve(maps,T,nodes(:,1:3));
            post = sox.BatteryECM.atSOC(curve,z);
        end
        validOCV = estimate(1) >= base(1,2) && estimate(1) <= base(end,2);
        if validOCV
            ocvId = estimate(1);
            upId = ocvId-v-i*nodes(key,4);
        end
    end
    identified = nodes(key,4:6);
end
id = [ocvId;identified(1);upId;double(validOCV);rest];
resistance = [post(2);identified(2);post(3);double(accepted(2));post(4); ...
    maps.soc(js);maps.temperature_C(jt);nodes(key,1);nodes(key,2);identified(3);identified(2)*identified(3)];
next = [z;up;P(1,1);P(1,2);P(2,2);i;1;T;shiftedV;meanI;varI;rest;key;trendSOC;fit;nodes(:)];
end

function [next,estimate] = circuitRLS(state,phi,y,baseline,varI,p)
% Exponentially weighted recursive least squares in information form.
% 信息形式的带遗忘因子递归最小二乘。
lambda = p.lambdaAt1s^p.Ts;
G = lambda*reshape(state(1:16),4,4)+phi*phi';
cross = lambda*state(17:20)+phi*y;
yy = lambda*state(21)+y^2;
elapsed = state(22)+p.Ts;
next = [G(:);cross;yy;elapsed];
estimate = nan(1,4);
if elapsed < p.dynamicDwell_s || varI < p.excitationStd_A^2
    return
end
scale = sqrt(diag(G));
if any(scale <= 0), return; end
normalized = G./(scale*scale');
if rcond(normalized) < 1e-6, return; end
theta = (normalized\(cross./scale))./scale;
residual = sqrt(max(0,(yy-theta'*cross)/G(1,1)));
noiseLimit = max(p.dynamicMaxResidual_V,sqrt(2)*p.voltageStd_V);
a = theta(2);
if a <= 0 || a >= 1 || residual > noiseLimit || abs(y-phi'*theta) > 3*noiseLimit
    return
end

% ZOH gives y(k) = c + a*y(k-1) - R0*I(k) + (a*R0-(1-a)*R1)*I(k-1).
% 零阶保持下，c=(1-a)乘以 OCV 偏移，a=exp(-Ts/(R1*C1))。
r0 = -theta(3);
r1 = (a*r0-theta(4))/(1-a);
if r0 > 0 && r1 > 0
    c1 = -p.Ts/(r1*log(a));
    if c1 > 0 && isfinite(r1*c1)
        estimate = [baseline+theta(1)/(1-a),r0,r1,c1];
    end
end
end
