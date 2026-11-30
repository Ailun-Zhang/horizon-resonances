from cy_core import *
for name in ['bicubic','degree18']:
    path=ROOT/'flows'/f'{name}_exteriors.json';data=json.loads(path.read_text())
    for r in data['results']:
        if 'nonzero_mode_amplitude_estimates' in r:r['raw_rescaled_mode_projections_at_s20']=r.pop('nonzero_mode_amplitude_estimates')
        r['projection_warning']='Only the slowest projection isolates a homogeneous amplitude. Faster projections include nonlinear forcing and must not be read as stable-mode amplitudes.'
        r['mass_endpoint_warning']='Cancellation-sensitive endpoint estimate; use fit_diagnostics.json asymptotic fit for the reported mass.'
    dump(path,data)
