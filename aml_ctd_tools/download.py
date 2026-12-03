"""WiFi and SFTP helpers for downloading casts from the AML-6 (used by CTD_Data_Download.ipynb).

macOS uses `networksetup` and `/usr/bin/expect` + `sftp`; Windows uses `netsh` (SFTP on
Windows is done with paramiko in the notebook). Standard library only.
"""
import os
import subprocess
import tempfile
import time


# ── macOS ───────────────────────────────────────────────────────
def mac_wifi_interface():
    """Name of the Wi-Fi interface (e.g. 'en0')."""
    result = subprocess.run(['networksetup', '-listallhardwareports'],
                            capture_output=True, text=True)
    lines = result.stdout.splitlines()
    for i, line in enumerate(lines):
        if 'Wi-Fi' in line or 'AirPort' in line:
            for next_line in lines[i + 1: i + 4]:
                if next_line.startswith('Device:'):
                    return next_line.split('Device:')[1].strip()
    return 'en0'


def mac_connect(ssid, password):
    """Join the CTD's WiFi network, then wait 5 s for it to come up."""
    subprocess.run(['networksetup', '-setairportnetwork', mac_wifi_interface(), ssid, password],
                   capture_output=True)
    time.sleep(5)


def mac_disconnect(ssid):
    """Remove the CTD's network from the preferred WiFi networks."""
    subprocess.run(['networksetup', '-removepreferredwirelessnetwork', mac_wifi_interface(), ssid],
                   capture_output=True)


def mac_sftp_download(host, port, user, password, remote_dir, date_pattern, local_dir):
    """Download files matching *date_pattern* via /usr/bin/expect + sftp; return (stdout, stderr).

    Used on macOS because the Local Network privacy sandbox blocks Python's socket module
    (and therefore paramiko) from reaching 172.18.x.x addresses. System binaries such as
    /usr/bin/sftp are exempt from this restriction.

    Host-key checking is disabled so that CTD firmware updates or hardware replacements
    (which change the instrument's host key) never block a download.
    """
    script = (
        '#!/usr/bin/expect -f\n'
        'set timeout 60\n'
        f'spawn /usr/bin/sftp'
        f' -o StrictHostKeyChecking=no'
        f' -o UserKnownHostsFile=/dev/null'
        f' -P {port} {user}@{host}\n'
        'expect "password:"\n'
        f'send "{password}\\r"\n'
        'expect "sftp>"\n'
        f'send "cd {remote_dir}\\r"\n'
        'expect "sftp>"\n'
        f'send "lcd \\"{local_dir}\\"\\r"\n'
        'expect "sftp>"\n'
        f'send "mget *{date_pattern}*\\r"\n'
        'expect -timeout 120 "sftp>"\n'
        'send "bye\\r"\n'
        'expect eof\n'
    )
    with tempfile.NamedTemporaryFile(mode='w', suffix='.exp', delete=False) as fh:
        fh.write(script)
        script_path = fh.name
    try:
        result = subprocess.run(['/usr/bin/expect', script_path],
                                capture_output=True, text=True, timeout=180)
        return result.stdout, result.stderr
    finally:
        os.unlink(script_path)


# ── Windows ─────────────────────────────────────────────────────
def win_connect(ssid, password):
    """Add a WPA2 profile for the CTD's network, connect, then wait 5 s."""
    profile_xml = '\n'.join([
        '<?xml version="1.0"?>',
        '<WLANProfile xmlns="http://www.microsoft.com/networking/WLAN/profile/v1">',
        f'  <name>{ssid}</name>',
        f'  <SSIDConfig><SSID><name>{ssid}</name></SSID></SSIDConfig>',
        '  <connectionType>ESS</connectionType>',
        '  <connectionMode>manual</connectionMode>',
        '  <MSM><security>',
        '    <authEncryption>',
        '      <authentication>WPA2PSK</authentication>',
        '      <encryption>AES</encryption>',
        '      <useOneX>false</useOneX>',
        '    </authEncryption>',
        '    <sharedKey>',
        '      <keyType>passPhrase</keyType>',
        '      <protected>false</protected>',
        f'      <keyMaterial>{password}</keyMaterial>',
        '    </sharedKey>',
        '  </security></MSM>',
        '</WLANProfile>',
    ])
    xml_file = tempfile.NamedTemporaryFile(mode='w', suffix='.xml', delete=False,
                                           prefix='ctd_wifi_')
    xml_file.write(profile_xml)
    xml_file.close()
    try:
        subprocess.run(['netsh', 'wlan', 'add', 'profile', f'filename={xml_file.name}',
                        'user=current'], capture_output=True)
    finally:
        os.unlink(xml_file.name)
    subprocess.run(['netsh', 'wlan', 'connect', f'name={ssid}'], capture_output=True)
    time.sleep(5)


def win_disconnect(ssid):
    """Delete the CTD's WiFi profile and disconnect."""
    subprocess.run(['netsh', 'wlan', 'delete', 'profile', f'name={ssid}'], capture_output=True)
    subprocess.run(['netsh', 'wlan', 'disconnect'], capture_output=True)
