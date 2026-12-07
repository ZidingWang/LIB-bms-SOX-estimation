function [next,health] = SOH(s,iv,id,map,p)
%#codegen
% Capacity is updated from net ampere-hours between two SOC anchors.
% 用两个 SOC 锚点之间的净安时量更新容量。
q = s(1);
net = s(2);
if s(8) ~= 0
    net = net+sox.BatteryECM.effectiveCurrent(s(3),p.etaCharge)*p.Ts/3600;
end
zFirst = s(4);
ahFirst = s(5);
latched = s(6);
haveAnchor = s(7);
pairs = s(9);
sinceAnchor = s(11)+p.Ts;
update = 0;
event = 0;

if p.enableRLS
    % Capacity in identification mode uses OCV from the joint regression.
    % 在线辨识模式下，容量更新使用来自联合回归的 OCV。
    anchorV = id(1);
    kind = 2;
    ready = id(4) ~= 0 && sinceAnchor >= p.dynamicCooldown_s && ...
        abs(anchorV-s(10)) <= p.dynamicMaxRate_Vps*p.Ts;
else
    anchorV = iv(2);
    kind = 1;
    quietReady = id(5) >= p.anchorRest_s;
    if ~quietReady, latched = 0; end
    ready = quietReady && latched == 0;
end
atReferenceT = abs(iv(3)-p.capacityTemperature_C) <= p.capacityTemperatureBand_C;
if ready && atReferenceT && anchorV >= map(1,2) && anchorV <= map(end,2)
    [z,slope] = sox.BatteryECM.socFromOCV(map,anchorV);
    if slope >= p.minSlope_V
        latched = double(kind == 1);
        event = kind;
        sinceAnchor = 0;
        if haveAnchor == 0
            zFirst = z;
            ahFirst = net;
            haveAnchor = 1;
        elseif abs(zFirst-z) >= p.anchorSpan
            candidate = (net-ahFirst)/(zFirst-z);
            if candidate >= p.minCapacityRatio*p.fresh_Ah && candidate <= p.maxCapacityRatio*p.fresh_Ah
                gain = 1/(1+min(pairs,2));
                q = q+gain*(candidate-q);
                pairs = pairs+1;
                update = 1;
                zFirst = z;
                ahFirst = net;
            end
        end
    end
end
next = [q;net;iv(1);zFirst;ahFirst;latched;haveAnchor;1;pairs;id(1);sinceAnchor];
if event == 0, anchorV = NaN; end
health = [q;q/p.fresh_Ah;anchorV;update;event;zFirst;net;pairs];
end
