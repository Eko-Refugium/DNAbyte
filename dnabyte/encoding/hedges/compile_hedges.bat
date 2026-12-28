@echo off
REM Set up Visual Studio environment
call "C:\Program Files\Microsoft Visual Studio\2022\Community\VC\Auxiliary\Build\vcvars64.bat"

REM Compile hedges_python for Python 3.13
cl /EHsc /LD /I"C:\Users\kaya\AppData\Local\Programs\Python\Python313\include" /I"C:\Users\kaya\AppData\Local\Programs\Python\Python313\Lib\site-packages\pybind11\include" hedges_python.cpp HEDGES-main\DNAcode.cpp HEDGES-main\RSecc.cpp hedges_encode.cpp hedges_wrapper.cpp dna_export.cpp hedges_decode.cpp /link /LIBPATH:"C:\Users\kaya\AppData\Local\Programs\Python\Python313\libs" python313.lib /OUT:hedges_python.pyd

echo.
echo Compilation complete! Check for hedges_python.pyd
