from pyspextool.io.query_simbad import query_simbad
from pyspextool.setup_utils import pyspextool_setup
from pyspextool.pyspextoolerror import pySpextoolError
import pytest



# SIMBAD outages that should skip the live test instead of failing it
SIMBAD_BUSY = ("504 Server Error: Gateway Time-out", "TAP service too busy")


@pytest.mark.simbad
def test_query_simbad():
    try:
        _check_query_simbad()
    except AssertionError:
        raise
    except Exception as error:
        if any(text in str(error) for text in SIMBAD_BUSY):
            pytest.skip(f"SIMBAD is busy: {error}")
        raise


def _check_query_simbad():

    result = query_simbad('HD 12345')

    assert result == {'name':'HD  12345', 'sptype':'G8III','vmag':8.770,
                      'bmag':9.520}
    

    with pytest.raises(pySpextoolError):

        result = query_simbad('HD 00000')


    result = query_simbad(['02:00:48.75','-12:52:29.9'])

    assert result == {'name':'HD  12345', 'sptype':'G8III','vmag':8.770,'bmag':9.520}


    result = query_simbad({'id':'HD  12345','sptype':'G8III','vmag':8.77, 'bmag':9.52})

    assert result == {'name':'HD  12345', 'sptype':'G8III','vmag':8.770,'bmag':9.520}



def _simbad_down(**kwargs):
    raise RuntimeError("No mirror responded")


def test_query_simbad_dict_does_not_need_simbad(monkeypatch):
    # A dictionary input never touches SIMBAD, so it works even when SIMBAD is down
    import pyspextool.io.query_simbad as qs
    monkeypatch.setattr(qs.Simbad, "find_mirror", _simbad_down)
    result = query_simbad({'id':'HD  12345','sptype':'G8III','vmag':8.77, 'bmag':9.52})
    assert result['name'] == 'HD  12345'


def test_query_simbad_raises_when_simbad_down(monkeypatch):
    import pyspextool.io.query_simbad as qs
    monkeypatch.setattr(qs.Simbad, "find_mirror", _simbad_down)
    with pytest.raises(pySpextoolError, match="SIMBAD is not reachable"):
        query_simbad('HD 12345')
