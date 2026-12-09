"""Hosted CI browser smoke; serves actual ES modules over loopback."""
from pathlib import Path
from threading import Thread
from http.server import ThreadingHTTPServer, SimpleHTTPRequestHandler
from functools import partial
from playwright.sync_api import sync_playwright
import json, tempfile, struct

root=Path(__file__).resolve().parents[1]/'web'
server=ThreadingHTTPServer(('127.0.0.1',0),partial(SimpleHTTPRequestHandler,directory=str(root)))
Thread(target=server.serve_forever,daemon=True).start()
try:
    with sync_playwright() as p:
        browser=p.chromium.launch(headless=True)
        page=browser.new_page()
        page.goto(f'http://127.0.0.1:{server.server_port}/')
        page.select_option('#fluid-model','density')
        page.locator('#fluid-form button').click()
        assert page.locator('#fluid-output').inner_text()=='1000 kg/m³'
        page.select_option('#fluid-model', 'reynolds')
        page.locator('#fluid-form button').click()
        assert page.locator('#fluid-output').inner_text() == '200000 1'
        page.locator('#pi-form button').click()
        groups = page.locator('#pi-output').inner_text().splitlines()
        assert groups == ['Rank 3. Independent groups: 2.', 'Π1 = ρ^(-1) × U^(-1) × L^(-1) × μ',
                          'Π2 = ρ^(-1) × U^(-2) × L^(-2) × F']
        page.locator('#pi-form [name=variables]').fill('a,b')
        page.locator('#pi-form button').click()
        assert 'one variable name per matrix column' in page.locator('#pi-output').inner_text()
        page.select_option('#fluid-model','hydrostatic_pressure')
        page.locator('#fluid-form button').click()
        assert page.locator('#fluid-output').inner_text()=='19613.3 Pa'
        page.select_option('#fluid-model','plane_force')
        page.locator('#fluid-form button').click()
        assert page.locator('#fluid-output').inner_text()=='177720 N'
        page.select_option('#fluid-model','floating_fraction')
        page.locator('#fluid-form button').click()
        assert page.locator('#fluid-output').inner_text()=='0.8 1'
        page.select_option('#fluid-model','manometer_three')
        page.locator('#fluid-form button').click()
        assert page.locator('#fluid-output').inner_text()=='113325 Pa'
        page.select_option('#fluid-model','partial_gate_force')
        page.locator('#fluid-form button').click()
        assert page.locator('#fluid-output').inner_text()=='40000 N'
        page.locator('#path-form button[type=submit]').click()
        assert page.locator('#path-output').inner_text()=='Pressure change: 12000 Pa\nFinal pressure: 113325 Pa'
        page.click('#path-add')
        page.locator('#path-rows [data-dz]').last.fill('-0.5')
        page.locator('#path-form button[type=submit]').click()
        assert page.locator('#path-output').inner_text()=='Pressure change: 17000 Pa\nFinal pressure: 118325 Pa'
        page.locator('#path-rows button').last.click()
        page.locator('#path-form button[type=submit]').click()
        assert page.locator('#path-output').inner_text()=='Pressure change: 12000 Pa\nFinal pressure: 113325 Pa'
        page.locator('#profile-form button').click()
        assert page.locator('#profile-output').inner_text()=='Fx: 40000 N\nFz: 40000 N\nMoment: 146666.6667 N·m'
        page.select_option('#fluid-model','prism_buoyancy')
        page.locator('#fluid-form button').click()
        assert page.locator('#fluid-output').inner_text()=='56000 N'
        page.locator('#kin-form button').click()
        kin=json.loads(page.locator('#kin-output').inner_text())
        assert kin['velocity']==[0,1,0] and kin['vorticity']==[0,0,2]
        assert kin['acceleration']==[-1,0,0] and kin['samples']==41
        from math import cos,sin,dist
        assert dist(kin['finalPosition'],[cos(1),sin(1),0])<4e-9
        page.fill('#kin-J','0,0,0,0,0,0,0,0,0')
        page.fill('#kin-local','1,0,0')
        page.select_option('#kin-mode','pathline')
        page.locator('#kin-form button').click()
        kin=json.loads(page.locator('#kin-output').inner_text())
        assert abs(kin['finalPosition'][0]-1.5)<1e-12
        page.locator('#balance-form button').click()
        balance=json.loads(page.locator('#balance-output').inner_text())
        assert balance['mass_residual']==0 and balance['wall_force']==[-1400,800,0]
        assert balance['fluid_on_wall_moment']==[0,0,-800]
        page.locator('#head-form button').click()
        head=json.loads(page.locator('#head-output').inner_text())
        assert abs(head['shaftPowerIntoFluid']-10000)<1e-8
        page.locator('#bern-form button').click()
        bern=json.loads(page.locator('#bern-output').inner_text())
        assert bern['pressure2']==114000
        assert abs(bern['gradeLines1'][1]-bern['gradeLines2'][1])<1e-12
        page.locator('#cyl-form button').click()
        cyl=json.loads(page.locator('#cyl-output').inner_text())
        assert cyl['u']==6 and cyl['cp']==-3
        for method in ('multigrid','cg','wasm-cg'):
            page.select_option('#grid','63')
            page.select_option('#method',method)
            page.click('#run')
            page.wait_for_function("document.querySelector('#output').textContent.startsWith('{')")
            r=json.loads(page.locator('#output').inner_text())
            assert r['ok'] and r['converged'] and r['relativeResidual']<=1e-9,r
        with tempfile.NamedTemporaryFile(suffix='.bin') as f:
            f.write(struct.pack('<3d',3,4,12));f.flush()
            page.set_input_files('#file',f.name);page.click('#stream')
            page.wait_for_function("document.querySelector('#output').textContent.startsWith('{')")
            r=json.loads(page.locator('#output').inner_text())
            assert r['ok'] and r['norm']==13,r
        page.select_option('#grid','511')
        page.select_option('#method','cg')
        page.click('#run');page.click('#cancel')
        assert page.locator('#output').inner_text()=='Cancelled.'
        page.get_by_role('link', name='Flow calculations', exact=False).click()
        page.wait_for_selector('#model option', state='attached')
        ids = page.locator('#model option').evaluate_all('(options) => options.map(o => o.value)')
        for model_id in ids:
            page.select_option('#model', model_id)
            page.locator('#compute button').click()
            assert page.locator('#result dd').count() > 0, model_id
        page.select_option('#model', 'area_mach_supersonic')
        page.locator('#compute button').click()
        assert abs(float(page.locator('#result dd').first.inner_text()) - 2) < 1e-9
        page.select_option('#model', 'darcy_factor')
        page.locator('#fields input').first.fill('3000')
        page.locator('#compute button').click()
        assert '4000' in page.locator('#result').inner_text()
        page.get_by_role('link', name='Numerical laboratory', exact=False).click()
        page.wait_for_selector('#fluid-model option', state='attached')
        page.get_by_role('link', name='Planar truss analysis').click()
        assert page.locator('#results tbody tr').count() == 6
        assert page.locator('#results tbody tr').first.locator('td').nth(1).inner_text() == '400'
        truss_data = json.loads(page.locator('#model').input_value())
        truss_data['joints'][2] = [2,0]
        page.locator('#model').fill(json.dumps(truss_data))
        page.locator('#form button').click()
        assert page.locator('#message').inner_text() and page.locator('#results tbody tr').count() == 0
        page.get_by_role('link', name='Numerical laboratory', exact=False).click()
        page.get_by_role('link', name='Simply supported beam').click()
        assert '500 N (left), 500 N (right)' in page.locator('#output').inner_text()
        page.select_option('#chart', 'deflection')
        page.fill('#station', '5')
        page.locator('#form button').click()
        assert 'outside the beam' in page.locator('#output').inner_text()
        page.get_by_role('link', name='Numerical laboratory', exact=False).click()
        page.get_by_role('link', name='Thermal calculations').click()
        page.wait_for_selector('#model option', state='attached')
        assert page.locator('h1').inner_text() == 'Thermal calculations'
        for model_id in page.locator('#model option').evaluate_all('(opts) => opts.map(o => o.value)'):
            page.select_option('#model', model_id)
            page.locator('#compute button').click()
            assert page.locator('#result dd').count() > 0, model_id
        page.select_option('#model', 'polytropic')
        page.locator('#fields input').nth(3).fill('1')
        page.locator('#compute button').click()
        assert float(page.locator('#result dd').nth(1).inner_text()) == 300
        page.get_by_role('link', name='Numerical laboratory', exact=False).click()
        page.get_by_role('link', name='One-dimensional field solvers').click()
        assert 'cell flux imbalance' in page.locator('#result').inner_text()
        page.select_option('#problem', 'bar')
        assert 'Left reaction: -2000 N' in page.locator('#result').inner_text()
        page.select_option('#problem', 'flow')
        page.fill('#velocity', '10000')
        page.select_option('#scheme', 'central')
        page.locator('#compute button').click()
        assert 'Peclet' in page.locator('#result').inner_text()
        page.get_by_role('link', name='Numerical laboratory', exact=False).click()
        page.get_by_role('link', name='Mechanical vibrations').click()
        page.wait_for_selector('#trace polyline')
        vib=json.loads(page.locator('#vibration-output').inner_text())
        assert vib['omega_n']==5
        page.locator('#harmonic-form button').click()
        harmonic=json.loads(page.locator('#harmonic-output').inner_text())
        assert abs(harmonic['displacement_amplitude']-.5)<1e-12
        page.locator('#decrement-form button').click()
        assert abs(json.loads(page.locator('#decrement-output').inner_text())['decrement']-0.6931471805599453)<1e-12
        page.fill('#vibration-form [name=c]','0')
        page.locator('#harmonic-form button').click()
        assert 'Error:' in page.locator('#harmonic-output').inner_text()
        page.select_option('#vibration-form [name=mode]','step')
        page.locator('#vibration-form button').click()
        assert page.locator('#trace polyline').count()==1
        page.get_by_role('link',name='Numerical laboratory',exact=False).click()
        page.get_by_role('link',name='Multi-DOF modal analysis').click()
        page.wait_for_function("document.querySelector('#mdof-output').textContent.startsWith('{')")
        mdof=json.loads(page.locator('#mdof-output').inner_text())
        assert len(mdof['omega'])==3 and abs(mdof['eigenvalues'][0]-(2-2**.5))<1e-10
        assert mdof['scaled_residual']<1e-11 and len(mdof['harmonic']['real'])==3
        page.fill('#mdof-input','{"masses":[0],"K":[[1]]}')
        page.locator('#mdof-form button').click()
        assert 'Masses must be positive' in page.locator('#mdof-output').inner_text()
        page.get_by_role('link',name='Laboratory home').click()
        page.get_by_role('link',name='Continuous-member vibrations').click()
        page.wait_for_function("document.querySelector('#continuous-output').textContent.startsWith('{')")
        continuous=json.loads(page.locator('#continuous-output').inner_text())
        assert continuous['kind']=='beam' and len(continuous['modes'])==4
        assert abs(continuous['modes'][0]['dimensionless_root']-1.875104068711961)<1e-10
        assert continuous['modes'][0]['shape_samples'][0]['amplitude']==0
        page.fill('#continuous-input','{"kind":"string","length":1,"tension":0,"linear_density":1}')
        page.locator('#continuous-form button').click()
        assert 'tension must be positive' in page.locator('#continuous-output').inner_text()
        page.get_by_role('link',name='Numerical laboratory').click()
        page.get_by_role('link',name='Control systems').click()
        page.wait_for_function("document.querySelector('#control-output').textContent.startsWith('{')")
        control=json.loads(page.locator('#control-output').inner_text())
        assert control['analysis']['stability']=='stable'
        assert len(control['analysis']['poles'])==2
        assert control['response']['sample_count']==101
        assert len(control['frequency_response'])==40
        page.fill('#control-input',json.dumps({'numerator':[1,0,0],'denominator':[1,1]}))
        page.locator('#control-form button').click()
        assert page.locator('#control-output').inner_text().startswith('Error:')
        browser.close()
finally:
    server.shutdown()
