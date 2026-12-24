import { useProjectStore } from "../stores/useProjectStore";
import { documentApi } from "../api/api";
import { withLinkedApplets } from "../components/applet/appletDocs";

// Deletes the given documents. The answer carries the project that is left, so
// nothing is reloaded after it. Returns false on failure.
export const deleteDocuments = async (docOids: string[]) => {
  // A deleted workflow takes its applets with it.
  const allOids = withLinkedApplets(useProjectStore.getState().getProject(), docOids);
  const data = await documentApi.remove(allOids);
  if (!data) {
    return false;
  }
  useProjectStore.getState().setCurrentProject(data.project);
  return true;
};
