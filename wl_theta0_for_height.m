function theta0 = wl_theta0_for_height(h, geom, fallbackTheta0)
%WL_THETA0_FOR_HEIGHT Effective down-looking beam angle for a candidate height.
%
% demo_river_sim points the beam to [L/2, W/2, 0] first, then applies
% beam.el_offset_deg, where positive means further downward. Therefore the
% model angle relative to the horizontal water plane is:
% theta0(h) = atan2(h, horizontal_distance_to_target) + el_offset.

if nargin < 3
    fallbackTheta0 = NaN;
end

theta0 = fallbackTheta0;
if ~isstruct(geom) || ~isfinite(h) || h <= 0
    return;
end

needed = {'radarX', 'radarY', 'targetX', 'targetY', 'elOffsetDeg'};
for k = 1:numel(needed)
    if ~isfield(geom, needed{k}) || ~isfinite(geom.(needed{k}))
        return;
    end
end

horizontalDistance = hypot(geom.targetX - geom.radarX, geom.targetY - geom.radarY);
if horizontalDistance <= 0
    return;
end

theta0 = atan2(h, horizontalDistance) + deg2rad(geom.elOffsetDeg);
end
