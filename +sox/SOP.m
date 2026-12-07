function power = SOP(obs,health,map,p,T)
%#codegen
% Bidirectional power capability for instantaneous, 1, 10, 30 and 60 s requests.
% 计算瞬时及 1、10、30、60 秒的双向功率能力。
% Discharge is positive and charge is negative.
% 放电为正，充电为负。
% Each horizon returns Id, Ic, discharge/charge W, voltage bounds and limiting causes.
% 每个时长返回充放电电流、充放电功率、端电压边界及限幅原因。
horizons=sox.BatteryECM.PulseSeconds;
power=zeros(8*numel(horizons),1);
if nargin<5, T=25; end
z=obs(1);
if z<map(1,1), power(:)=NaN; return; end
p.socMin=max(p.socMin,map(1,1));
if T<=p.chargeAllowedAbove_C, p.chargeLimit_A=0; end
up=obs(2);
q=health(1);
m=sox.BatteryECM.atSOC(map,z);
r0=m(2);
ocv=sox.BatteryECM.ocvPolynomials(map);
for j=1:numel(horizons)
    h=horizons(j);
    if h==0
        % A direction is disabled at its SOC boundary even for an immediate request.
        % 某方向达到对应的 SOC 边界时，瞬时请求也会被禁止。
        dSoc=inf; cSoc=inf;
        if z<=p.socMin, dSoc=0; end
        if z>=p.socMax, cSoc=0; end
    else
        dSoc=max(0,z-p.socMin)*3600*q/h;
        cSoc=max(0,p.socMax-z)*3600*q/(h*p.etaCharge);
    end
    [id,vd,~,rd]=limit(1,p.dischargeLimit_A,dSoc);
    [ic,vcLow,vcHigh,rc]=limit(-1,p.chargeLimit_A,cSoc);
    % Sustainable power uses the lowest terminal voltage along the pulse.
    % 持续功率按脉冲期间最低端电压计算。
    power(8*(j-1)+(1:8))=[id;ic;id*max(0,vd);ic*max(0,vcLow);vd;vcHigh;rd;rc];
end

    function [current,vLow,vHigh,reason]=limit(direction,hardware,socLimit)
        maxA=min(hardware,socLimit);
        reason=1;
        if socLimit<hardware, reason=2; end
        if h==0
            beforeDrop=m(1)-up;
            headroom=beforeDrop-p.voltageMin_V;
            if direction<0, headroom=p.voltageMax_V-beforeDrop; end
            voltageLimit=max(0,headroom/r0);
            if voltageLimit<maxA, maxA=voltageLimit; reason=3; end
            current=direction*maxA;
            vLow=beforeDrop-current*r0;
            vHigh=vLow;
            return
        end
        [vLow,vHigh]=pulseRange(z,up,direction*maxA,h,q,r0,m(3),m(4),map,ocv,p.etaCharge);
        if (direction>0 && vLow<p.voltageMin_V) || (direction<0 && vHigh>p.voltageMax_V)
            % At any fixed time, terminal voltage decreases as signed current increases.
            % 任一固定时刻，端电压随有符号电流增大而单调下降。
            % Bisect the current limit against the voltage bounds over the entire pulse.
            % 按整个脉冲期间的电压边界二分求解限流值。
            lo=0; hi=maxA;
            for it=1:32
                mid=(lo+hi)/2;
                [l,u]=pulseRange(z,up,direction*mid,h,q,r0,m(3),m(4),map,ocv,p.etaCharge);
                if (direction>0 && l>=p.voltageMin_V) || (direction<0 && u<=p.voltageMax_V)
                    lo=mid;
                else
                    hi=mid;
                end
            end
            maxA=lo;
            reason=3;
            [vLow,vHigh]=pulseRange(z,up,direction*maxA,h,q,r0,m(3),m(4),map,ocv,p.etaCharge);
        end
        current=direction*maxA;
    end
end

function [vMin,vMax]=pulseRange(z,up,i,h,q,r0,r1,tau,map,ocv,eta)
% Hold RC parameters at the initial operating point during the short pulse.
% 短脉冲内将 RC 参数固定在起始工作点。
rate=-sox.BatteryECM.effectiveCurrent(i,eta)/(3600*q);
j=1;
last=size(map,1)-1;
while j<last && (z>map(j+1,1) || (z==map(j+1,1) && rate>0))
    j=j+1;
end
t0=0;
vMin=inf; vMax=-inf;
transient=up-i*r1;
for n=1:size(map,1)
    t1=h;
    if rate<0 && j>1
        t1=min(h,max(t0,(map(j,1)-z)/rate));
    elseif rate>0 && j<last
        t1=min(h,max(t0,(map(j+1,1)-z)/rate));
    end
    % Substitute the linear SOC trajectory into the local OCV cubic.
    % 将线性 SOC 轨迹代入该区间的 OCV 三次多项式。
    x=z+rate*t0-map(j,1);
    c=ocv(:,1,j);
    [e,slope]=sox.BatteryECM.evaluate(c,x);
    p=[c(1)*rate^3; (3*c(1)*x+c(2))*rate^2; slope*rate; e-i*(r0+r1)];
    a=transient*exp(-t0/tau);
    dt=t1-t0;
    v0=p(4)-a;
    v1=sox.BatteryECM.evaluate(p,dt)-a*exp(-dt/tau);
    vMin=min(vMin,min(v0,v1));
    vMax=max(vMax,max(v0,v1));
    if dt>0 && (map(j+1,2)-map(j,2))*rate*a<0
        % Find interior extrema when OCV and polarization change in opposite directions.
        % OCV 与极化项变化方向相反时，求取区间内的端电压极值。
        times=stationaryTimes(p,a,tau,dt);
        for k=1:numel(times)
            t=times(k);
            value=sox.BatteryECM.evaluate(p,t)-a*exp(-t/tau);
            vMin=min(vMin,value);
            vMax=max(vMax,value);
        end
    end
    if t1>=h, break; end
    t0=t1;
    if rate>0, j=j+1; else, j=j-1; end
end
end

function times=stationaryTimes(p,a,tau,dt)
% The third derivative has at most one zero. Use it to bracket roots of the lower derivatives.
% 三阶导数至多有一个零点，利用它依次包围低阶导数的零点。
bounds=[0 dt];
ratio=-6*p(1)*tau^3/a;
if ratio>0 && ratio<1
    t=-tau*log(ratio);
    if t<dt, bounds=[0 t dt]; end
end
d2=crossings(bounds,[0 6*p(1) 2*p(2)],-a/tau^2,tau);
times=crossings([0 d2 dt],[3*p(1) 2*p(2) p(3)],a/tau,tau);
end

function points=crossings(bounds,c,a,tau)
points=zeros(1,numel(bounds)-1);
count=0;
for k=1:numel(bounds)-1
    low=bounds(k); high=bounds(k+1);
    left=derivative(low,c,a,tau);
    right=derivative(high,c,a,tau);
    if left==0 && k>1
        count=count+1;
        points(count)=low;
    elseif (left<0 && right>0) || (left>0 && right<0)
        for iteration=1:28
            mid=(low+high)/2;
            value=derivative(mid,c,a,tau);
            if (value<0)==(left<0), low=mid; else, high=mid; end
        end
        count=count+1;
        points(count)=(low+high)/2;
    end
end
points=points(1:count);
end

function value=derivative(t,c,a,tau)
value=(c(1)*t+c(2))*t+c(3)+a*exp(-t/tau);
end
