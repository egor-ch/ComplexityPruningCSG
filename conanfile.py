"""Configures Conan package manager."""
from conan import ConanFile
from conan.tools.cmake import CMakeToolchain, CMake, cmake_layout

# pylint: disable-next=invalid-name
required_conan_version = ">=2.0"


class WLTConan(ConanFile):
    """Specific Conan options and methods."""
    _cmake_project = 'wlt'
    _cmake_values = ['on', 'off']

    settings = 'os', 'compiler', 'build_type', 'arch'
    generators = 'CMakeDeps'

    requires = 'eigen/[>=3.4]', 'fmt/[>=11.0]', 'range-v3/[>=0.12]', 'yaml-cpp/[>=0.8]'
    test_requires = 'gtest/[>=1.15 <2]', 'benchmark/[>=1.8]'
    tool_requires = 'cmake/[>=3.18]'

    _cmake_default_options = {
        'check': 'on',
        'build': 'on',
        'documentation': 'off',
        'test': 'on',
        'coverage': 'off',
        'benchmark': 'off',
        'warn_as_error': 'off',
        'march_native': 'on',
        'build_analysis': 'off',
    }
    _cmake_options = dict.fromkeys(_cmake_default_options.keys(), _cmake_values)
    default_options = _cmake_default_options | {
        'build_dir': 'build',
        'user_preset': 'on',
    }
    options = _cmake_options | {'build_dir': ['ANY'], 'user_preset': _cmake_values}

    def layout(self):
        """Customization of the directory structure."""
        cmake_layout(self, build_folder=str(self.options.build_dir))

    def generate(self):
        """Customization of the `conan install` command."""
        ctc = CMakeToolchain(self)
        for option, value in self.options.items():
            if option in self._cmake_options:
                ctc.cache_variables[(self._cmake_project + '_' + option).upper()] = value.upper()
        if not self.options.user_preset:
            ctc.user_presets_path = False
        ctc.generate()

    def build(self):
        """Customization of the `conan build` command."""
        cmake = CMake(self)
        cmake.configure()
        cmake.build()
        if self.options.documentation:
            cmake.build(target='doc')
        if self.options.test:
            cmake.test(target='coverage' if self.options.coverage else None)
        if self.options.benchmark:
            cmake.test(target='benchmarks')
        if self.options.build_analysis:
            cmake.test(target='build_analysis')
