function RoCrateExporter() {
    this.init();
}

$.extend(RoCrateExporter.prototype, ELNLIMSPlugin.prototype, {

    init: function () {
        console.log("Plugin loaded");
    },
    // Extended Sample Type
    sampleTypeDefinitionsExtension: {
        "MASS_SPECTROMETRY_ANALYSIS": {
            extraToolbar: function (mode, sample) {

                var toolbarModel = [];
                
                if (mode === FormMode.VIEW) {

                  var isExporting = false;
                  
                  // Creates a button  
                    var $btn = FormUtil.getButtonWithText("RO-Crate / SDRF Export", function () {

                        // Hard block against multiple clicks
                        if (isExporting) return;
                        isExporting = true;
                      
                        // Lock button
                        $btn.prop("disabled", true);
                        $btn.text("Exporting...");
                      
                        // Extracts data
                        var msaCode = sample.permId;
                        var space = sample.spaceCode;
                        var project = sample.projectCode;
                    
                        console.log("Start export for:", msaCode, "Space:", space, "Project:", project);
                  
                        if (!mainController || !mainController.serverFacade || !mainController.serverFacade.sessionInfo) {
                            console.error("ServerFacade or SessionInfo is not available");
                            return;
                        }
                        
                        // Session-Token
                        var sessionToken = mainController.serverFacade.sessionInfo.sessionToken;
                        
                        // HTTP-Request to FastAPI
                        var url = `/api/export/${msaCode}?space=${encodeURIComponent(space)}&project=${encodeURIComponent(project)}`;
                        
                        // Fetch call
                        fetch(url, {
                            method: "GET",
                            headers: { "Authorization": sessionToken }
                        })

                        // Processed response (returns a ZIP file)
                        .then(response => {
                            if (!response.ok) throw new Error("Export failed");
                            return response.blob();
                        })
                        .then(blob => {
                            // Download in browser
                            var link = document.createElement("a");
                            link.href = window.URL.createObjectURL(blob);
                            link.download = "rocrate_" + msaCode + ".zip";
                            document.body.appendChild(link);
                            link.click();
                            link.remove();
                            console.log("Download started");
                        })
                        .catch(err => {
                            console.error(err);
                            alert("Export failed");
                        })
                        .finally(() => {
                            // Always run (even if there are errors)
                            isExporting = false;
                            $btn.prop("disabled", false);
                            $btn.text("RO-Crate / SDRF Export");
                        });                             
                    });

                    toolbarModel.push({
                        component: $btn,
                        tooltip: "Export this analysis as an RO-Crate (including SDRF) in a ZIP file"
                    });
                }

                return toolbarModel;
            }
        }
    }
});

profile.plugins.push(new RoCrateExporter());