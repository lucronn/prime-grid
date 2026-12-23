for (uint i=lane; i<nstrikes; i+=256) {
        uint4 row=strikes[(m-1)*nstrikes+i];
        uint s=row.x & 65535;
        uint inv_step=row.x >> 16;
        uint high=(uint)(start >> 32);
        uint rem=reduce((uint)start,s,row.y);
        rem=reduce(rem+high*(0u-row.y*s),s,row.y);
        uint offset=reduce((s-rem)*inv_step,s,row.y);
        uint first=(row.w & 65535)*s;
        uint stride=(row.w >> 16)*s;
        for (uint j=first+offset; j<length; j+=stride)
            atomic_or(marked+(j>>5),1u<<(j&31));
        // When s divides 2pm, q is always 1 modulo s.
        if (row.z==0xffffffffu) continue;
        offset+=row.z;
        if (offset>=s) offset-=s;
        for (uint j=first+offset; j<length; j+=stride)
            atomic_or(marked+(j>>5),1u<<(j&31));
    }
