<?xml version="1.0" encoding="ISO-8859-1"?>
<!-- Edited by XMLSpy® -->
<xsl:stylesheet version="1.0" xmlns:xsl="http://www.w3.org/1999/XSL/Transform">
<xsl:output method="html" version="1.0" encoding="UTF-8" indent="yes"/>

<xsl:template match="/">
  <html>
  <body>
  <h2>Supported grids</h2>
    <table border="1">
      <tr bgcolor="#ffffff">
        <th align="left">Machine name</th>
        <th align="left">Description</th>
        <th align="left">OS</th>
        <th align="left">Max tasks per node</th>
        <th align="left">Processors per node</th>

      </tr>
      <xsl:for-each select="config_machines/machine">
      <tr>
          <td align="center"><xsl:value-of select="@MACH"/></td>
          <td align="center"><xsl:value-of select="@DESC"/></td> 
          <td align="center"><xsl:value-of select="@OS"/></td> 
          <td align="center"><xsl:value-of select="@MAX_TASKS_PER_NODE"/></td> 
          <td align="center"><xsl:value-of select="@PES_PER_NODE"/></td> 
      </tr>
      </xsl:for-each>
    </table>
  </body>
  </html>
</xsl:template>
</xsl:stylesheet>
