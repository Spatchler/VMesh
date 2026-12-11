workspace "sandbox"
    architecture "x64"
    toolset "gcc"

    cppdialect ("C++23")

    configurations {
        "debug",
        "release",
        "dist"
    }

    filter "configurations:debug"
        defines {"_DEBUG", "_PROFILING"}
        runtime "Debug"
        symbols "On"
        filter {"system:linux", "action:gmake"}
            buildoptions {"-g"} -- For core files
    filter "configurations:release"
        defines {"_RELEASE"}
        runtime "Release"
        optimize "Speed"
        symbols "On"
    filter "configurations:dist"
        defines {"_DIST"}
        runtime "Release"
        optimize "Speed"
        symbols "Off"

    filter "system:macosx"
        defines {"_MACOSX"}

    filter "system:linux"
        defines {"_LINUX"}

    filter "system:windows"
        defines {"_WINDOWS", "uint=uint32_t"}

outputdir = "%{cfg.buildcfg}/%{cfg.system}/%{cfg.architectrure}" 
project "cli"
    kind "ConsoleApp"
    language "C++"
    targetname "vmesh"
    targetdir ("cli/bin/" .. outputdir)
    objdir ("cli/bin-int/" .. outputdir)

    files {
        "cli/src/**.hpp",
        "cli/src/**.cpp",
        "cli/include/**.hpp",
        "cli/include/**.cpp",
        "dependencies/src/**.cpp",
        "dependencies/src/**.c",
        "dependencies/include/**.h",
        "dependencies/include/**.hpp"
    }

    includedirs {
        "cli/include",
        "dependencies/include",
        "include",
        "/usr/include"
    }

    libdirs {
        "dependencies/libs",
        "bin/" .. outputdir
    }

    links {
        "pthread",
        "boost_program_options",
        "assimp",
        "VMesh",
    }

project "VMesh"
    kind "StaticLib"
    language "C++"
    targetname "VMesh"
    targetdir ("bin/" .. outputdir)
    objdir ("bin-int/" .. outputdir)

    files {
        "src/**.hpp",
        "src/**.cpp",
        "include/VMesh/**.hpp",
        "include/VMesh/**.cpp",
        "dependencies/src/**.cpp",
        "dependencies/src/**.c",
        "dependencies/include/**.h",
        "dependencies/include/**.hpp"
    }

    includedirs {
        "include/VMesh",
        "dependencies/include",
        "/usr/include"
    }

    links {
        "assimp"
    }

