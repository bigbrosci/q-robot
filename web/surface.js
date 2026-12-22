"use strict";

// Same Cartesian conventions as brain/surface.py. No wrapping through vacuum.
const slabGeometry = (() => {
    const dot = (a,b) => a.reduce((s,x,i) => s+x*b[i],0);
    const cross = ([x,y,z],[a,b,c]) => [y*c-z*b,z*a-x*c,x*b-y*a];
    const unit = a => a.map(x => x/Math.hypot(...a));
    function measure({cell, atoms}, pair = null) {
        const [a,b,c] = cell;
        const area = Math.hypot(...cross(a,b)), normal = unit(cross(a,b));
        const period = Math.abs(dot(normal,c));
        if (![area,period].every(x => Number.isFinite(x) && x > 1e-10))
            throw new Error("Slab mode needs a full unit cell.");
        const heights = atoms.map(row => ((dot(normal,row.slice(1)) % period)+period) % period)
            .sort((x,y) => x-y);
        heights.push(heights[0]+period);
        let gap = 0;
        for (let i=1; i<heights.length; i++) gap = Math.max(gap, heights[i]-heights[i-1]);
        const result = {normal, area_A2:area, repeat_A:period, largest_gap_A:gap, nuclear_span_A:period-gap};
        if (!pair) return result;
        const [i,j] = pair;
        if (i === j || !atoms[i] || !atoms[j]) throw new Error("Choose two different atoms.");
        const delta = atoms[j].slice(1).map((v,k) => v-atoms[i][k+1]);
        const axis = unit(a), length = Math.hypot(...a);
        const x = dot(delta,axis), y = dot(delta,cross(normal,axis));
        const bx = dot(b,axis), by = area/length;
        function candidate(n) {
            const m = Math.round((x-n*bx)/length);
            return {r:Math.hypot(x-n*bx-m*length,y-n*by),m,n};
        }
        let best = candidate(Math.round(y/by));
        const low = Math.ceil((y-best.r)/by), high = Math.floor((y+best.r)/by);
        if (![low,high].every(Number.isSafeInteger) || high-low > 10000)
            throw new Error("Surface basis too skewed for a reliable measurement.");
        for (let n=low; n<=high; n++) {
            const other = candidate(n);
            if (other.r < best.r) best = other;
        }
        const height = dot(delta,normal);
        result.pair = {indices_zero_based:pair, image_shift_ab:[-best.m,-best.n],
            distance_A:Math.hypot(best.r,height), signed_height_A:height,
            lateral_A:best.r, direct_A:Math.hypot(...delta)};
        return result;
    }

    // Rotate the normal onto screen z (top) or positive screen y (side).
    function orientation(normal, side) {
        const target = side ? [0,1,0] : [0,0,1];
        const q = [...cross(normal,target),1+dot(normal,target)];
        return Math.hypot(...q) < 1e-12 ? [1,0,0,0] : unit(q);
    }
    return {measure, orientation};
})();
if (typeof module !== "undefined") module.exports = slabGeometry;
