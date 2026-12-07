function [next,energy] = SOE(state,iv,obs,health,map,p)
%#codegen
% Standard SOE compares remaining and full-charge energy at the same constant current.
% 标准 SOE 比较相同恒流下的剩余可用能量和满充可用能量。
% Duty-dependent remaining discharge energy uses a load forecast in watts.
% 工况剩余放电能量采用基于历史数据的负载功率预测，单位为瓦。
% SOE percent is 100*energy(1). Entries 2 to 4 are standard remaining, standard full and forecast Wh.
% SOE 百分比为 100*energy(1)，第 2 至 4 项分别为标准剩余能量、标准满充能量和工况预测能量（Wh）。
[next,forecast]=forecastLoad(state,iv,p);
if obs(1)<map(1,1)
    energy=[nan(4,1);forecast;nan(2,1)]; return
end
z=min(p.socMax,max(p.socMin,obs(1)));
q=health(1);
c=cat(2,sox.BatteryECM.ocvPolynomials(map), ...
    sox.BatteryECM.polynomials(map(:,1),map(:,3:4)));
[standard,cutStd]=integrate(z,q,p.standardCurrent_A,false,map(:,1),c,p);
[full,~]=integrate(p.socMax,q,p.standardCurrent_A,false,map(:,1),c,p);
[predicted,cutPred]=integrate(z,q,forecast,true,map(:,1),c,p);
soe=0;
if full>0, soe=min(1,max(0,standard/full)); end
energy=[soe;standard;full;predicted;forecast;cutStd;cutPred];
end

function [wh,cut]=integrate(z,q,load,isPower,soc,coeffs,p)
wh=0; cut=z;
% Descend the SOC grid until the first voltage, power or SOC limit.
% 沿 SOC 网格向下积分，直到首次达到电压、功率或 SOC 限制。
for j=numel(soc)-1:-1:1
    upper=min(z,soc(j+1))-soc(j);
    lower=max(p.socMin,soc(j))-soc(j);
    if upper<=lower, continue; end
    ocv=coeffs(:,1,j);
    if isPower
        curve=coeffs(:,2,j);
        n=max(1,ceil((upper-lower)/p.energySocStep-1e-10));
        points=linspace(upper,lower,n+1);
    else
        curve=ocv-load*(coeffs(:,2,j)+coeffs(:,3,j));
        points=[upper,voltageTurns(curve,lower,upper),lower];
    end
    za=upper;
    [va,ok]=voltage(za,ocv,curve,load,isPower,p.voltageMin_V);
    if ~ok, cut=soc(j)+za; return; end
    for k=2:numel(points)
        zb=points(k);
        [vb,ok]=voltage(zb,ocv,curve,load,isPower,p.voltageMin_V);
        atCutoff=~ok;
        if atCutoff
            % Refine the cutoff within the bracket using the same interpolated voltage.
            % 在包围区间内用同一条插值电压曲线细化截止点。
            good=za; bad=zb;
            for iteration=1:28
                mid=(good+bad)/2;
                [~,feasible]=voltage(mid,ocv,curve,load,isPower,p.voltageMin_V);
                if feasible, good=mid; else, bad=mid; end
            end
            zb=good;
            vb=voltage(zb,ocv,curve,load,isPower,p.voltageMin_V);
        end
        if isPower
            average=(va+vb)/2;
        else
            % Simpson's rule integrates the standard-load cubic exactly.
            % 辛普森公式精确积分标准负载下的三次电压曲线。
            vm=sox.BatteryECM.evaluate(curve,(za+zb)/2);
            average=(va+4*vm+vb)/6;
        end
        wh=wh+q*(za-zb)*average;
        za=zb; va=vb; cut=soc(j)+zb;
        if atCutoff, return; end
    end
end
end

function points=voltageTurns(c,low,high)
% A cubic can cross the voltage limit between two feasible endpoints.
% 三次电压曲线可能在两个可行端点之间越过截止电压。
a=3*c(1); b=2*c(2); d=c(3);
candidates=[NaN NaN];
if a==0
    if b~=0, candidates(1)=-d/b; end
else
    discriminant=b^2-4*a*d;
    if discriminant>0
        radical=sqrt(discriminant);
        if b<0, radical=-radical; end
        q=-(b+radical)/2;
        candidates=[q/a,d/q];
    end
end
points=sort(candidates(candidates>low & candidates<high),'descend');
end

function [v,ok]=voltage(x,ocv,curve,load,isPower,vMin)
if isPower
    % High-voltage solution of P = I*(OCV-R0*I).
    % 求取 P = I*(OCV-R0*I) 的高电压解。
    e=sox.BatteryECM.evaluate(ocv,x);
    r=sox.BatteryECM.evaluate(curve,x);
    d=e^2-4*r*load;
    v=(e+sqrt(max(0,d)))/2;
    ok=d>=0 && v>vMin;
else
    v=sox.BatteryECM.evaluate(curve,x);
    ok=v>vMin;
end
end

function [next,forecast] = forecastLoad(state,iv,p)
%#codegen
% Update the signed average power after each configured net discharge energy window.
% 每达到配置的净放电能量窗口，更新一次有符号平均功率。
% The previous held sample alone contributes to the elapsed interval.
% 已经过的采样区间内仅使用上一拍保持的功率值。
forecast=state(1);
energy=state(2);
seconds=state(3);
lastWatts=state(4);
width=p.forecastWindow_Wh;
if state(5)>0
    total=energy+lastWatts*p.Ts/3600;
    if lastWatts>0 && total>=width
        firstTime=(width-energy)*3600/lastWatts;
        avg=width*3600/(seconds+firstTime);
        forecast=forecast+p.forecastWeight*(avg-forecast);
        remainder=max(0,total-width);
        extra=floor(remainder/width);
        if extra>0
            forecast=lastWatts+(forecast-lastWatts)*(1-p.forecastWeight)^extra;
        end
        energy=remainder-extra*width;
        seconds=energy*3600/lastWatts;
    elseif total>0
        energy=total;
        seconds=seconds+p.Ts;
    else
        energy=0;
        seconds=0;
    end
end
next=[forecast;energy;seconds;iv(1)*iv(2);1];
end
