# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Re-rig the retained exact native field and add two non-actuating regional references."""
import author as a


def region_rig():
    command=a.rig()
    end=command.rfind("]}")
    assert end>0
    nodes=[f'{{iri:"{iri}",parent:0,swing_twist_rad:[0,0,0,0],solver_regime:0,epistemic_tier:6,confidence_q8:180}}'
           for iri in a.OPEN_REGIONS]
    return command[:end]+","+",".join(nodes)+command[end:]


def rerig():
    h=a.native
    run=a.ROOT/"native-e/full-field"
    previous=a.ROOT/"canonical/export"
    name=a.SLUG
    asset=previous/(name+".10d")
    field=previous/(name+".sdfb")
    rows=a.source().replace(a.rig(),region_rig())
    h.run_source(run,rows)
    leaf=run/"export"/(name+".10d")
    assert h.section_bytes(leaf,1)==h.section_bytes(asset,1)
    assert h.sha(run/"export"/(name+".sdfb"))==h.sha(field)
    assert h.unpack_from("<H",h.section_bytes(leaf,16),8)[0]==27


if __name__=="__main__":
    rerig()
