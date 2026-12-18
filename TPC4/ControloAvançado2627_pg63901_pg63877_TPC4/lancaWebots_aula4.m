function lancaWebots_aula4(versao)
%LANCAWEBOTS_AULA4  Abre o Webots com o pendulo invertido num carrinho e o observador de ordem reduzida.
%
%   lancaWebots_aula4            -> versao dos alunos (webots_aula4_alunos)
%   lancaWebots_aula4('docente') -> versao completa (webots_aula4)
%
%   O controlador e um ficheiro MATLAB (observador_carrinho.m): o proprio Webots
%   abre uma segunda sessao de MATLAB para o correr (demora ~20 s a arrancar).
%   Teclas no Webots (clicar primeiro na vista 3D): 1 reduzida, 2 completa, 3 derivada, N ruido, D empurrao.
%
%   Se o Webots nao for encontrado: setenv('WEBOTS_HOME','C:\Program Files\Webots')
%   ou abrir o mundo a mao (File > Open World).
%   Se o Webots nao encontrar o MATLAB: Tools > Preferences > General >
%   "MATLAB command" (ex.: C:\Program Files\MATLAB\R2026a\bin\matlab.exe).

if nargin < 1, versao = 'alunos'; end
raiz = fileparts(mfilename('fullpath'));
switch lower(versao)
    case {'docente', 'professor', 'teacher'}, pasta = 'webots_aula4';
    case {'alunos', 'aluno', 'students'},     pasta = 'webots_aula4_alunos';
    otherwise, error('Usar ''alunos'' ou ''docente''.');
end
mundo = fullfile(raiz, pasta, 'worlds', 'aula4_carrinho_pendulo.wbt');
if ~isfile(mundo), error('Nao encontrei o mundo do Webots em %s', mundo); end

% Com o MATLAB R2026a e o Webots R2025a, o launcher do Webots so carrega a
% biblioteca na execucao em que cria este ficheiro; nas seguintes falha
% ("Could not find file protofile_...h"). Apagando-o, e criado de novo.
dd = dir(fullfile(tempdir, 'protofile_matlab_*_webots_*.m'));
for k = 1:numel(dd)
    try, delete(fullfile(dd(k).folder, dd(k).name)); catch, end
end

wh = getenv('WEBOTS_HOME');
if ispc
    cand = {fullfile(wh, 'msys64', 'mingw64', 'bin', 'webotsw.exe'), ...
            'C:\Program Files\Webots\msys64\mingw64\bin\webotsw.exe', ...
            fullfile(getenv('LOCALAPPDATA'), 'Programs', 'Webots', 'msys64', 'mingw64', 'bin', 'webotsw.exe')};
    exe = primeiroQueExiste(cand);
    if isempty(exe), erroWebots(mundo); end
    cmd = sprintf('start "" "%s" --mode=realtime "%s"', exe, mundo);
elseif ismac
    app = primeiroQueExiste({wh, '/Applications/Webots.app'});
    if isempty(app), erroWebots(mundo); end
    cmd = sprintf('open -a "%s" "%s" --args --mode=realtime', app, mundo);
else
    exe = primeiroQueExiste({fullfile(wh, 'webots'), '/usr/local/webots/webots', '/usr/bin/webots', '/snap/bin/webots'});
    if isempty(exe), exe = 'webots'; end
    cmd = sprintf('unset LD_LIBRARY_PATH; "%s" --mode=realtime "%s" > /dev/null 2>&1 &', exe, mundo);
end
fprintf('A arrancar o Webots (%s)...\n', pasta);
fprintf('  O Webots vai abrir uma 2a sessao de MATLAB para o controlador; aguarda ~20 s.\n');
if system(cmd) ~= 0, erroWebots(mundo); end
end

function p = primeiroQueExiste(cand)
p = '';
for k = 1:numel(cand)
    if ~isempty(cand{k}) && exist(cand{k}, 'file'), p = cand{k}; return, end
end
end

function erroWebots(mundo)
error(['Nao consegui arrancar o Webots automaticamente.\n' ...
       'Define WEBOTS_HOME (ex.: setenv(''WEBOTS_HOME'',''C:\\Program Files\\Webots''))\n' ...
       'ou abre o mundo a mao: %s'], strrep(mundo, '\', '\\'));
end
