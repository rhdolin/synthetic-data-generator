# Startup file for VS Code terminals in this workspace (see .vscode/settings.json):
# load the user's normal bash setup, then activate the project's .venv.
[ -f ~/.bashrc ] && . ~/.bashrc
_venv="$(dirname "${BASH_SOURCE[0]}")/../.venv/bin/activate"
[ -f "$_venv" ] && . "$_venv"
unset _venv
