"""The calibration review must remain usable without nominated standards."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd
from jilfema.modules import quant_page as P


def test_calibration_without_usable_standards():
    original=P.S
    try:
        P.S={}
        base={"Compound":"A","File":"S1","Type":"Sample","Nominal":np.nan,
              "Response":100.,"Sample name":"Sample 1","IS response":np.nan,
              "IS used":"","Calculated":np.nan,"Found":True}
        cases=[pd.DataFrame([base]),
               pd.DataFrame([dict(base,Type="Standard")]),
               pd.DataFrame([base]).iloc[:0],
               pd.DataFrame([dict(base,**{"IS used":"IS1","Type":"Standard","Nominal":1.})])]
        for res in cases:
            fig=P.calibration_fig("A",None,res,is_used="",highlight="S1")
            assert any("No usable standards" in a.text for a in fig.layout.annotations)
            assert len(fig.data[0].x)==0
            assert not any(t.name=="Fit" for t in fig.data)
        # The neighbouring model/weighting comparison used the same empty-mask pattern.
        P._weighting_table("A",pd.DataFrame([base]),"")
    finally:
        P.S=original


def test_standard_exclusion_keeps_points_in_the_correct_trace():
    original=P.S
    try:
        P.S={"qb_excl":{("Std2","A")}}
        res=pd.DataFrame([{"Compound":"A","File":f,"Type":"Standard","Nominal":x,
                           "Response":x*100.,"Sample name":f,"IS response":np.nan,"Calculated":x}
                          for f,x in [("Std1",1.),("Std2",2.)]])
        fig=P.calibration_fig("A",None,res)
        assert list(fig.data[0].x)==[1.]
        assert list(fig.data[1].x)==[2.]
        P.S["qb_excl"]={("Std1","A"),("Std2","A")}
        fig=P.calibration_fig("A",None,res)
        assert len(fig.data[0].x)==0 and len(fig.data[1].x)==2
        assert any("No usable standards" in a.text for a in fig.layout.annotations)
    finally:
        P.S=original


if __name__=="__main__":
    for name,fn in list(globals().items()):
        if name.startswith("test_"):
            fn();print("passed:",name)
