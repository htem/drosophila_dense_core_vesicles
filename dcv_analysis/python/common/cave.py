"""One way to open a CAVE client, used by every script here that talks to CAVE.

`caveclient.CAVEclient("<datastack>")` alone looks the datastack's server up in
`~/.cloudvolume/secrets/cave_datastack_to_server_map.json`, and any call that names a server rewrites that file. A
wrong entry there (it happened on 2026-11-30: `brain_and_nerve_cord` pointed at `cave.fanc-fly.com`, which has no info
service) breaks every script that relied on it. So the server is named here and the file is neither read nor written.
`global.daf-apis.com` resolves BANC, FANC and the FlyWire datastacks.
"""
import inspect
import warnings

GLOBAL_SERVER = "https://global.daf-apis.com"


def cave_client(datastack="brain_and_nerve_cord"):
    """CAVE client for `datastack` on the global server, leaving the local datastack-to-server map alone."""
    import caveclient   # imported here: most scripts that import this module's siblings never touch CAVE
    if "write_server_cache" in inspect.signature(caveclient.CAVEclient).parameters:
        return caveclient.CAVEclient(datastack, server_address=GLOBAL_SERVER, write_server_cache=False)
    warnings.warn(f"caveclient {caveclient.__version__} has no write_server_cache: opening {datastack} on "
                  f"{GLOBAL_SERVER} will rewrite ~/.cloudvolume/secrets/cave_datastack_to_server_map.json")
    return caveclient.CAVEclient(datastack, server_address=GLOBAL_SERVER)
