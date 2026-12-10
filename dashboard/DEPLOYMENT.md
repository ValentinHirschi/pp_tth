# Dashboard hosting

The owner’s current public entry link is in `~/.local/state/pp-tth-dashboard/public-url`. The file contains a bearer credential. The directory is mode `0700`, and both `public-url` and `entry-token` are mode `0600`.

Cloudflare forwards to the dashboard host’s Tailscale HTTPS endpoint on port `8463`. Tailscale Serve terminates that connection and forwards to loopback port `18463`. The dashboard origin permits only the page, stylesheet, JavaScript, two fonts, the pinned `data.json`, its drawings file `drawings.json`, and the sanitized campaign observation. It refreshes the observation on an authenticated request after five minutes. If the observation fails, the page displays its pinned campaign records.

Opening `/?token=<entry-token>` or `/access/<entry-token>/` sets a secure, HTTP-only session cookie and redirects the browser to `/`. Subsequent same-origin asset requests use the cookie. The origin and connector suppress request-URI logging.

## Service status and recovery

The two units in `dashboard/systemd/` are installed under `~/.config/systemd/user`. Both are enabled on the lingering user manager, independently of T3. The service working directory `~/.local/share/pp-tth-dashboard` points to this checkout’s `dashboard/` directory. The owner-only file `~/.config/pp-tth-dashboard/tunnel.env` sets `DASHBOARD_TAILNET_NAME` to the host’s full Tailscale DNS name.

```sh
systemctl --user is-enabled pp-tth-dashboard.service pp-tth-dashboard-public.service
systemctl --user is-active pp-tth-dashboard.service pp-tth-dashboard-public.service
loginctl show-user "$USER" -p Linger
```

To bring up a stopped deployment, use `systemctl --user start pp-tth-dashboard.service pp-tth-dashboard-public.service`. Static file changes take effect on the next request. To reload the HTTP or campaign observer code, use `systemctl --user restart pp-tth-dashboard.service`. An origin-only restart keeps the public hostname and entry credential.

The Cloudflare connector uses the same Quick Tunnel mode as the other local dashboards. It obtains a hostname when the connector process starts. A connector restart was tested and assigned a new hostname. A host reboot also starts a fresh connector. The existing `entry-token` persists. Once the connector is ready, its post-start hook atomically writes the new link to `public-url`. The stop hook clears that file. Use the current file to renew any previously shared link after a hostname change. A T3-only restart leaves both user services running.

The connector validates the upstream certificate against the configured Tailscale DNS name and sends that name in the HTTP Host header. The unit configures a loopback-only Cloudflare metrics listener on port `18464`. Its `/ready` endpoint returns 200 for a connected tunnel. The `pp-tth-dashboard` state directory pins the installed `cloudflared` package through a Nix GC root. The host owner manages the Tailscale Serve rule.
